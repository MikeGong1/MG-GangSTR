// Taken from https://github.com/tfwillems/HipSTR/blob/master/src/bam_io.cpp

#include <sstream>
#include <cstdlib>
#include <cstring>

#include "bam_io.h"
#include "src/cpu_kernels.h"
#include "htslib/hfile.h"
//#include "error.h"
#include "stringops.h"

void BamAlignment::ExtractSequenceFields(){
  int32_t length = b_->core.l_qseq;
  bases_.resize(length);
  qualities_.resize(length);
  if (length == 0)
    return;
  
  cpu::kernels().decode(length, bam_get_seq(b_), bam_get_qual(b_),
                        &bases_[0], &qualities_[0]);

  // Rebuild the CIGAR operations
  int32_t num_cigar_ops = b_->core.n_cigar;
  uint32_t* cigars      = bam_get_cigar(b_);
  cigar_ops_.clear();
  for (int32_t i = 0; i < num_cigar_ops; ++i)
    cigar_ops_.push_back(CigarOp(bam_cigar_opchr(cigars[i]), bam_cigar_oplen(cigars[i])));
  
  built_ = true;
}


void BamHeader::parse_read_groups(){
  assert(read_groups_.empty());
  std::stringstream ss; ss << header_->text;
  std::string line;
  std::vector<std::string> tokens;
  while (std::getline(ss, line)){
    if (string_starts_with(line, "@RG")){
      split_by_delim(line, '\t', tokens);
      ReadGroup rg;
      for (int i = 1; i < tokens.size(); i++){
	if (string_starts_with(tokens[i], "ID:"))
	  rg.SetID(tokens[i].substr(3));
	else if (string_starts_with(tokens[i], "SM:"))
	  rg.SetSample(tokens[i].substr(3));
	else if (string_starts_with(tokens[i], "LB:"))
	  rg.SetLibrary(tokens[i].substr(3));
      }
      tokens.clear();
      read_groups_.push_back(rg);
    }
  }
}

// Keep only the used bytes in the overlap window, not HTSlib's rounded
// allocation. Without requested qualities the terminal run is all 0xff.
// Any record with auxiliary data is copied in full.
void BamCramReader::WindowRead::store(const bam1_t* record, bool no_quality) {
  core = record->core;
  id = record->id;
  end = bam_endpos(record);
  length = record->l_data;
  int used = length;
  if (no_quality && bam_get_aux(record) == record->data + length)
    used -= core.l_qseq;
  payload.assign(record->data, record->data + used);
}

void BamCramReader::WindowRead::restore(bam1_t* record) const {
  // These are the private, bam_init1-owned buffers of the reader.
  if (record->m_data < static_cast<uint32_t>(length)) {
    auto bytes = static_cast<uint8_t*>(std::realloc(record->data, length));
    if (!bytes) PrintMessageDieOnError("Failed to restore CRAM read", M_ERROR, false);
    record->data = bytes;
    record->m_data = length;
  }
  record->core = core;
  record->id = id;
  record->l_data = length;
  std::memcpy(record->data, payload.data(), payload.size());
  if (payload.size() < static_cast<size_t>(length))
    std::memset(record->data + payload.size(), 0xff, length - payload.size());
}

bool BamCramReader::SetRegion(const std::string& chrom, int32_t start, int32_t end, bool locus){
  if (locus && in_->is_cram && start >= 0 && end > start && header_->ref_id(chrom) >= 0) {
    bool seek = !streaming_ || chrom_ != chrom || start < start_;
#if HTS_VERSION >= 102100
    // A slice spanning a large gap can materialize many Mb of reference
    // for no queried record. Use the index only when its first overlapping
    // container is strictly beyond the current stream position. The query
    // still starts at the original 0-based coordinate and has no end cap.
    if (!seek && start > end_) {
      off_t target;
      auto fd = in_->fp.cram;
      if (cram_index_extents(fd, header_->ref_id(chrom), start+1, start+1, &target, nullptr) == 0)
        seek = target > htell(cram_fd_get_fp(fd));
    }
#endif
    if (seek) {
      hts_itr_destroy(iter_);
      iter_ = sam_itr_queryi(idx_, header_->ref_id(chrom), start, INT32_MAX);
      buffered_ = 0;
      chrom_ = chrom;
      min_offset_ = 0;
    } else {
      // End coordinates need not be sorted. Compact in input order and keep
      // the look-ahead record even if the next window ends before it.
      size_t kept = 0;
      for (size_t i = 0; i < buffered_; ++i) {
        if (window_[i]->end > start)
          window_[kept++].swap(window_[i]);
      }
      buffered_ = kept;
    }
    start_ = start;
    end_ = end;
    cursor_ = 0;
    streaming_ = iter_ != NULL;
    return streaming_;
  }
  streaming_ = false;
  bool reuse_offset = (min_offset_ != 0 && chrom.compare(chrom_) == 0 && start >= start_);
  if (reuse_offset && first_aln_.GetEndPosition() > start && first_aln_.Position() < end)
    reuse_offset = false;
  //std::cerr << chrom << "\t" << start << std::endl;
  std::stringstream region;
  region << chrom << ":" << start+1 << "-" << end;
  std::string region_str = region.str();
  hts_itr_destroy(iter_); // Destroy previous allocations
  iter_ = sam_itr_querys(idx_, header_->header_, region_str.c_str());

  if (iter_ != NULL){
    chrom_ = chrom;
    start_ = start;

    if (reuse_offset)
      if (iter_->n_off == 1 && min_offset_ >= iter_->off[0].u && min_offset_ <= iter_->off[0].v)
	iter_->off[0].u = min_offset_;

    min_offset_ = 0;
    return true;
  }
  else {
    chrom_      = "";
    start_      = -1;
    min_offset_ = 0;
    return false;
  }
}

bool BamCramReader::GetNextAlignment(BamAlignment& aln){
  if (iter_ == NULL) return false;

  if (streaming_) {
    // The CRAM iterator and GangSTR use half-open [start,end) coordinates.
    // Stop before the first record at end, keeping it for the next locus.
    if (cursor_ == buffered_) {
      // Decode directly into the caller's reusable slot. Only overlaps
      // and the one-record lookahead require reconstruction on later calls.
      do {
        if (sam_itr_next(in_, iter_, aln.b_) < 0) return false;
      } while (bam_endpos(aln.b_) <= start_);
      if (buffered_ == window_.size()) window_.emplace_back(new WindowRead);
      window_[buffered_++]->store(aln.b_, no_quality_);
      if (aln.b_->core.pos >= end_) return false;
    } else {
      const auto& current = *window_[cursor_];
      if (current.core.pos >= end_) return false;
      current.restore(aln.b_);
    }
    ++cursor_;
  } else if (sam_itr_next(in_, iter_, aln.b_) < 0){
    hts_itr_destroy(iter_);
    iter_ = NULL;
    return false;
  }

  if (!in_->is_cram && min_offset_ == 0){
    first_aln_  = aln;
    min_offset_ = iter_->curr_off;
  }

  // Set up alignment instance variables
  aln.built_   = false;
  aln.file_    = path_;
  aln.length_  = aln.b_->core.l_qseq;
  aln.pos_     = aln.b_->core.pos;
  aln.end_pos_ = bam_endpos(aln.b_);
  return true;
}



bool BamCramMultiReader::SetRegion(const std::string& chrom, int32_t start, int32_t end, bool locus){
  aln_heap_.clear();
  for (int32_t reader_index = 0; reader_index < bam_readers_.size(); reader_index++){
    if (!bam_readers_[reader_index]->SetRegion(chrom, start, end, locus))
      return false;
    if (bam_readers_[reader_index]->GetNextAlignment(cached_alns_[reader_index])){
      if (merge_type_ == ORDER_ALNS_BY_POSITION)
	aln_heap_.push_back(std::pair<int32_t, int32_t>(-cached_alns_[reader_index].Position(), reader_index));
      else if (merge_type_ == ORDER_ALNS_BY_FILE)
	aln_heap_.push_back(std::pair<int32_t, int32_t>(-reader_index, reader_index));
      else
	PrintMessageDieOnError("Invalid merge order in SetRegion()", M_ERROR, false);
    }
  }
  std::make_heap(aln_heap_.begin(), aln_heap_.end());
  return true;
}

bool BamCramMultiReader::GetNextAlignment(BamAlignment& aln){
  if (aln_heap_.empty())
    return false;
  if (bam_readers_.size() == 1) {
    // With a single source the heap only encodes whether we have a record.
    aln.TakeRaw(cached_alns_[0]);
    if (!bam_readers_[0]->GetNextAlignment(cached_alns_[0])) aln_heap_.clear();
    return true;
  }
  std::pop_heap(aln_heap_.begin(), aln_heap_.end());
  int32_t reader_index = aln_heap_.back().second;
  aln_heap_.pop_back();

  // Assign optimal alignment to provided reference
  aln.TakeRaw(cached_alns_[reader_index]);

  // Add reader's next alignment to the cache
  if (bam_readers_[reader_index]->GetNextAlignment(cached_alns_[reader_index])){
    if (merge_type_ == ORDER_ALNS_BY_POSITION)
      aln_heap_.push_back(std::pair<int32_t, int32_t>(-cached_alns_[reader_index].Position(), reader_index));
    else if (merge_type_ == ORDER_ALNS_BY_FILE)
      aln_heap_.push_back(std::pair<int32_t, int32_t>(-reader_index, reader_index));
    else
      PrintMessageDieOnError("Invalid merge order in GetNextAlignment()", M_ERROR, false);

    std::push_heap(aln_heap_.begin(), aln_heap_.end());
  }
  return true;
}


void compare_bam_headers(const BamHeader* hdr_a, const BamHeader* hdr_b, const std::string& file_a, const std::string& file_b){
  std::stringstream error_msg;
  if (hdr_a->num_seqs() != hdr_b->num_seqs()){
    error_msg << "BAM header mismatch issue. BAM headers for files " << file_a << " and " << file_b << " must have the same number of reference sequences";
    PrintMessageDieOnError(error_msg.str(), M_ERROR, false);
  }

  for (int32_t i = 0; i < hdr_a->num_seqs(); ++i){
    if (hdr_a->ref_name(i).compare(hdr_b->ref_name(i)) != 0){
      error_msg << "BAM header mismatch issue. Order of reference sequences in BAM headers for files " << file_a << " and " << file_b << " must match";
      PrintMessageDieOnError(error_msg.str(), M_ERROR, false);
    }
    if (hdr_a->ref_length(i) != hdr_b->ref_length(i)){
      error_msg << "BAM header mismatch issue. Length of reference sequences in BAM headers for files " << file_a << " and " << file_b << " must match";
      PrintMessageDieOnError(error_msg.str(), M_ERROR, false);
    }
  }
}


void BamAlignment::TrimAlignment(int32_t min_read_start, int32_t max_read_stop, char min_base_qual){
  if (!built_)
    ExtractSequenceFields();
  assert(bases_.size() == qualities_.size());

  int ltrim = 0;
  int32_t start_pos = pos_;
  while ((start_pos < min_read_start) && cigar_ops_.size() > 0){
    // Check if we should stop trimming b/c the quality score is above the threshold
    bool qual_above_thresh = false;
    switch (cigar_ops_.front().Type){
    case 'M': case '=': case 'X': case 'I': case 'S':
      qual_above_thresh = (qualities_[ltrim] > min_base_qual);
      break;
    case 'D': case 'H':
      break;
    default:
      PrintMessageDieOnError("Invalid CIGAR option encountered in trimAlignment", M_ERROR, false);
      break;
    }
    if (qual_above_thresh)
      break;

    switch(cigar_ops_.front().Type){
    case 'M': case '=': case 'X':
      ltrim++;
      start_pos++;
      break;
    case 'D':
      start_pos++;
      break;
    case 'I': case 'S':
      ltrim++;
      break;
    case 'H':
      break;
    default:
      PrintMessageDieOnError("Invalid CIGAR option encountered in TrimAlignment", M_ERROR, false);
      break;
    }
    if (cigar_ops_.front().Length == 1)
      cigar_ops_.erase(cigar_ops_.begin(), cigar_ops_.begin()+1);
    else
      cigar_ops_.front().Length--;
  }

  int rtrim = 0, qual_string_len = qualities_.size()-1;
  int32_t end_pos = end_pos_;
  while ((end_pos > max_read_stop) && cigar_ops_.size() > 0){
    // Check if we should stop trimming b/c the quality score is above the threshold
    bool qual_above_thresh = false;
    switch(cigar_ops_.back().Type){
    case 'M': case '=': case 'X': case 'I': case 'S':
      qual_above_thresh = (qualities_[qual_string_len-rtrim] > min_base_qual);
      break;
    case 'D': case 'H':
      break;
    default:
      PrintMessageDieOnError("Invalid CIGAR option encountered in TrimAlignment", M_ERROR, false);
      break;
    }
    if (qual_above_thresh)
      break;

    switch(cigar_ops_.back().Type){
    case 'M': case '=': case 'X':
      rtrim++;
      end_pos--;
      break;
    case 'D':
      end_pos--;
      break;
    case 'I': case 'S':
      rtrim++;
      break;
    case 'H':
      break;
    default:
      PrintMessageDieOnError("Invalid CIGAR option encountered in trimAlignment", M_ERROR, false);
      break;
    }
    if (cigar_ops_.back().Length == 1)
      cigar_ops_.pop_back();
    else
      cigar_ops_.back().Length--;
  }

  assert(ltrim+rtrim <= bases_.size());
  bases_     = bases_.substr(ltrim, bases_.size()-ltrim-rtrim);
  qualities_ = qualities_.substr(ltrim, qualities_.size()-ltrim-rtrim);
  length_   -= (ltrim + rtrim);
  pos_       = start_pos;
  end_pos_   = end_pos;
}

void BamAlignment::TrimLowQualityEnds(char min_base_qual){
  return TrimAlignment(end_pos_+1, pos_-1, min_base_qual);
}
