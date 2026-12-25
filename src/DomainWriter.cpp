#include <fstream>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <iostream>

#define GEMMI_WRITE_IMPLEMENTATION
#include "./gemmi/to_pdb.hpp"
#include "./gemmi/to_mmcif.hpp"
#include "./gemmi/to_cif.hpp"

#include "PDPParameters.hpp"
#include "DomainWriter.hpp"
#include "Segment.hpp"
#include "SegmentComparator.hpp"

// TODO: set from git tag at build time
static const char* SOFTWARE_NAME    = "PDP++";
static const char* SOFTWARE_VERSION = "v1.0";
//static const char* REFERCENCE = "Under Preparation";
static const char* REFERCENCE = "?";

static std::string getSourceId(const gemmi::Structure& structure) {
  const std::string& entry_id = structure.get_info("_entry.id");
  return entry_id.empty() ? structure.name : entry_id;
}

static std::string makeTimestamp() {
  auto now = std::chrono::system_clock::now();
  auto tt  = std::chrono::system_clock::to_time_t(now);
  std::tm tm_utc{};
  gmtime_r(&tt, &tm_utc);
  char buf[32];
  std::strftime(buf, sizeof(buf), "%Y-%m-%dT%H:%M:%SZ", &tm_utc);
  return std::string(buf);
}

static DomainSeq filterDomainStructure(Domain& dom,
                                              gemmi::Structure& structure) {

  gemmi::Structure out_struct = structure;
  std::vector<std::vector<std::string>> data_for_json;
  out_struct.models.clear();
  DomainSeq out_domain;
  if (structure.models.empty()){
    out_domain.setValues(out_struct,"",data_for_json);
    return out_domain;
  }
  std::string fasta;
  int n_model = 0;  
  for (gemmi::Model& model : structure.models){
    n_model += 1;
    if (n_model > 1){
      break;
    }
    gemmi::Model out_model = model;
    out_model.chains.clear();
    for (int si = 0; si < dom.getNseg(); si++) {
      Segment& seg = dom.getSegmentAtPos(si);      
      for (gemmi::Chain& chain : model.chains) {
	gemmi::Chain out_chain = chain;
	if (PDPParameters::INPUT_FILETYPE == "pdb"){
	  out_chain.residues.clear();
	  out_chain.name = chain.name;
	  if (seg.getChain() == chain.name){
	    for (gemmi::Residue& res : chain.residues) {
	      int seqid = stoi(res.seqid.str());
	      if (seqid >= seg.getFromOrg() && seqid <= seg.getToOrg()){
		out_chain.residues.push_back(res);
	      }
	    }
	  }
	  if (!out_chain.residues.empty()){
	    gemmi::ResidueSpan polymer=out_chain.whole();
	    if (!polymer.empty()){
	      std::string seq = gemmi::make_one_letter_sequence(polymer);
	      // .pdb input has no label_seq_id/label_asym_id at all -- leave
	      // those slots empty rather than duplicating the auth values,
	      // so writeDomainJson() knows to omit them entirely.
	      std::vector<std::string> data_tmp  =  {std::to_string(si),
						     "", chain.name,
						     "", "",
						     std::to_string(seg.getFromOrg()), std::to_string(seg.getToOrg()),
						     seq};
	      data_for_json.push_back(data_tmp);
	      fasta += ">auth_asym_id=" + chain.name + " segment=" + std::to_string(si) + " start:auth_seq_id=" + std::to_string(seg.getFromOrg()) + " end:auth_seq_id=" + std::to_string(seg.getToOrg())  + "\n" + seq + "\n";
	    }
	    out_model.chains.push_back(std::move(out_chain));
	  }
	}else{
	  for (gemmi::ResidueSpan& sub : chain.subchains()){
	    out_chain.residues.clear();
	    std::string sub_id = sub.subchain_id();
	    if (seg.getChain() == sub_id){
	      for (gemmi::Residue& res : sub) {
		if (!is_integer(res.label_seq.str())){
		  // residue has no usable label_seq_id (e.g. no C-alpha was
		  // found for it in Structure.cpp, so it was never backfilled);
		  // it cannot be matched against a segment range, so skip it.
		  continue;
		}
		int seqid = std::stoi(res.label_seq.str());
		if (seqid >= seg.getFromOrg() && seqid <= seg.getToOrg()){
		  out_chain.residues.push_back(res);
		}
	      }
	    }
	    if (!out_chain.residues.empty()){
	      gemmi::ResidueSpan polymer=out_chain.whole();
	      if (!polymer.empty()){
		std::string seq = gemmi::make_one_letter_sequence(polymer);
		// mmCIF input: both schemes are always real here -- label from
		// the segment's own matching-scheme bounds (seg.getFromOrg/
		// getToOrg), auth from the complementary fields Main.cpp's
		// resolveOriginalCoords() populated alongside them.
		std::vector<std::string> data_tmp  =  {std::to_string(si),
						       sub_id, chain.name,
						       std::to_string(seg.getFromOrg()), std::to_string(seg.getToOrg()),
						       std::to_string(seg.getAuthFromOrg()), std::to_string(seg.getAuthToOrg()),
						       seq};
		data_for_json.push_back(data_tmp);
		fasta += ">label_asym_id=" + sub_id + " auth_asym_id=" + chain.name + " segment=" + std::to_string(si) + " start:label_seq_id=" + std::to_string(seg.getFromOrg()) + " end:label_seq_id=" + std::to_string(seg.getToOrg()) + " start:auth_seq_id=" + std::to_string(seg.getAuthFromOrg()) + " end:auth_seq_id=" + std::to_string(seg.getAuthToOrg())  + "\n" + seq + "\n";
	      }
	      out_model.chains.push_back(std::move(out_chain));
	    }
	  }
	}
      }
    }
    out_struct.models.push_back(std::move(out_model));
  }
  // set domain container
  out_domain.setValues(out_struct, fasta, data_for_json);
  return out_domain;
}


void listdomains(std::vector<Domain>& domains) {
  int i = -1;
  for (Domain& dom : domains) {
    i++;
    std::cout << "create DOMAIN" << i << ", ";

    int flag = 0;
    for (int j = 0; j < dom.getNseg(); j++) {
      if (flag > 0) std::cout << "+";
      std::cout << dom.getSegmentAtPos(j);
      flag++;
    }
    std::cout << ";\n";
  }
}

// .pml resi selections need one scheme, and it has to match whatever
// PyMOL's own cif_use_auth is set to when the structure is loaded, or the
// selection grabs the wrong residues -- so this honors --use-auth/
// --use-label explicitly rather than reusing Segment's own operator<<
// (which always prints whichever scheme the rest of the pipeline's
// internal matching logic is keyed to, not a user-selectable choice).
static void writeResiSelection(std::ostream& out, const Segment& seg) {
  if (PDPParameters::USE_AUTH_PRIMARY) {
    out << "(resi " << seg.getAuthFromOrg() << "-" << seg.getAuthToOrg()
        << " and chain " << seg.getAuthChain() << ")";
  } else {
    out << seg;
  }
}

void listdomains(std::vector<Domain>& domains, const std::string& filename) {
  std::ofstream output_file(filename);
  if (!output_file) {
    std::cerr << "Cannot open the output file: " << filename << "\n";
    return;
  }

  int i = -1;
  for (Domain& dom : domains) {
    i++;
    output_file << "create DOMAIN" << i << ", ";

    int flag = 0;
    for (int j = 0; j < dom.getNseg(); j++) {
      if (flag > 0) output_file << "+";
      writeResiSelection(output_file, dom.getSegmentAtPos(j));
      flag++;
    }
    output_file << ";\n";
  }
  output_file << "set grid_mode,1\n";
  output_file << "set grid_slot,2,DOM*\n";
}

static const std::vector<std::string> PDP_TAGS = {
  "ordinal", "source_id", "domain_number", "domain_count",
  "execution_time", "software_name", "software_version", "reference",
  "source_path"
};

void writeDomainFiles(std::vector<Domain>& domains,
		      std::vector<Domain>& naive_domains,
                      Structure& s,
                      const std::string& prefix,
                      std::vector<std::string>& OutFormats,
                      const std::string& input_path,
		      bool is_naive,
                      bool include_path,
                      const std::vector<std::string>& chains_processed,
                      bool single_chain_mode
		      ) {
  const std::string timestamp = makeTimestamp();
  const std::string source_id = getSourceId(s.structure);
  const int total = (int)naive_domains.size();

  auto survivedCleanup = [&](Domain& naive) {
    Segment& s0 = naive.getSegmentAtPos(0);
    for (Domain& d : domains)
      if (d.getSegmentAtPos(0).getChain() == s0.getChain() &&
          d.getSegmentAtPos(0).getFromOrg() == s0.getFromOrg())
        return true;
    return false;
  };

  std::vector<std::vector<std::vector<std::string>>> data_for_json;
  std::vector<std::string> tf_table;

  const bool want_json = std::find(OutFormats.begin(), OutFormats.end(), "JSON") != OutFormats.end();

  for (int di = 0; di < total; di++) {
    DomainSeq output = filterDomainStructure(naive_domains[di], s.structure);
    std::string survived = survivedCleanup(naive_domains[di]) ? "True" : "False";
    gemmi::Structure out_struct =  output.structure;
    std::string out_sequence =  output.sequence;
    data_for_json.push_back(output.data);
    tf_table.push_back(survived);
    //std::cout << out_sequence << std::endl;
    
    const int domain_num = di + 1;
    if (survived == "False" && !is_naive){
          continue;
    }
    for (std::string format: OutFormats){
      std::string ext = (format == "CIF") ? ".cif" :
	(format == "PDB") ? ".pdb" :
	(format == "JSON") ? ".json" :
	(format == "FASTA") ? ".fasta" :
	".txt";
      std::string outname = prefix + "_domain" + std::to_string(domain_num) + ext;      
      if (format == "CIF") {
	std::ofstream out(outname);
	if (!out) {
	  std::cerr << "Cannot open output file: " << outname << "\n";
	  continue;
	}
	gemmi::cif::Document doc;
	doc.blocks.resize(1);
	gemmi::cif::Block& block = doc.blocks[0];
	block.name = source_id + "_domain" + std::to_string(domain_num);

	const auto& existing_rows = s.pdp_rows;
	int ordinal = (int)existing_rows.size() + 1;
	
	std::vector<std::string> new_row = {
	  std::to_string(ordinal),
	  source_id,
	  std::to_string(domain_num),
	  std::to_string(total),
	  gemmi::cif::quote(timestamp),
	  SOFTWARE_NAME,
	  SOFTWARE_VERSION,
	  REFERCENCE,
	  include_path ? gemmi::cif::quote(input_path) : "?"
	};
	
	gemmi::cif::Loop& pdp_loop = block.init_loop("_pdp.", PDP_TAGS);
	for (auto& row : existing_rows){
	  pdp_loop.add_row(row);
	}
	pdp_loop.add_row(new_row);
	
	gemmi::MmcifOutputGroups groups(false);
	groups.atoms     = true;
	groups.group_pdb = true;
	gemmi::update_mmcif_block(out_struct, block, groups);
	
	gemmi::cif::write_cif_to_stream(out, doc);
      }
      
      if (format == "PDB") {
	std::ofstream out(outname);
	if (!out) {
	  std::cerr << "Cannot open output file: " << outname << "\n";
	  continue;
	}
	gemmi::write_minimal_pdb(out_struct, out);
      }
      
      if (format == "FASTA") {
	std::ofstream out(outname);
	if (!out) {
	  std::cerr << "Cannot open output file: " << outname << "\n";
	  continue;
	}
	out << out_sequence;
      }
    }
  }
  if (want_json) {
    writeDomainJson(naive_domains, data_for_json, tf_table, prefix, OutFormats, is_naive, chains_processed, single_chain_mode);
  }
}

void writeDomainJson(std::vector<Domain>& naive_domains,
		     const std::vector<std::vector<std::vector<std::string>>>& data_for_json,
		     const std::vector<std::string>& tf_table,
                     const std::string& prefix,
		     const std::vector<std::string>& OutFormats,
		     bool is_naive,
		     const std::vector<std::string>& chains_processed,
		     bool single_chain_mode) {
  std::string filename = prefix + ".json";
  std::ofstream out(filename);
  if (!out) {
    std::cerr << "Cannot open output file: " << filename << "\n";
    return;
  }

  std::vector<std::string> exts;
  for (std::string format : OutFormats){
    if (format == "CIF"){
      exts.push_back("cif");
    }
    if (format == "PDB"){
      exts.push_back("pdb");
    }
    if (format == "FASTA"){
      exts.push_back("fasta");
    }  
  }
    
  out << "{\"chains_processed\": [";
  for (size_t ci = 0; ci < chains_processed.size(); ci++) {
    out << "\"" << chains_processed[ci] << "\"";
    if (ci + 1 < chains_processed.size()) out << ", ";
  }
  out << "], \"single_chain_mode\": " << (single_chain_mode ? "true" : "false") << ",\n";
  // Full effective parameter set for this run (defaults or CLI-overridden via
  // the --helpfull flags in Main.cpp) -- always emitted, not just the ones
  // a user overrode, so a result is self-describing without needing the
  // original invocation.
  out << "\"parameters\": {"
      << "\"cut_off_value\": " << PDPParameters::CUT_OFF_VALUE << ", "
      << "\"cut_off_value1\": " << PDPParameters::CUT_OFF_VALUE1 << ", "
      << "\"cut_off_value2\": " << PDPParameters::CUT_OFF_VALUE2 << ", "
      << "\"cut_off_value1s\": " << PDPParameters::CUT_OFF_VALUE1S << ", "
      << "\"cut_off_value1m\": " << PDPParameters::CUT_OFF_VALUE1M << ", "
      << "\"ends_margin\": " << PDPParameters::ENDS << ", "
      << "\"endsend_margin\": " << PDPParameters::ENDSEND << ", "
      << "\"rg\": " << PDPParameters::RG << ", "
      << "\"rg1\": " << PDPParameters::RG1 << ", "
      << "\"td\": " << PDPParameters::TD << ", "
      << "\"td1\": " << PDPParameters::TD1 << ", "
      << "\"double_cut_bias\": " << PDPParameters::DBL << ", "
      << "\"max_size\": " << PDPParameters::MAXSIZE << ", "
      << "\"min_domain_length\": " << PDPParameters::MIN_DOMAIN_LENGTH << ", "
      << "\"min_chain_length\": " << PDPParameters::MIN_CHAIN_LENGTH << ", "
      << "\"min_struct_size\": " << PDPParameters::MIN_STRUCT_SIZE
      << "},\n";
  out << "\"domain_data\": [\n";
  std::vector<int> emitted_indices;
  for (int di = 0; di < (int)naive_domains.size(); di++) {
    if (tf_table[di] == "False" && !is_naive) continue;
    emitted_indices.push_back(di);
  }
  for (size_t ii = 0; ii < emitted_indices.size(); ii++) {
    int di = emitted_indices[ii];
    Domain& dom = naive_domains[di];
    std::string survived = tf_table[di];

    out << "  {\n";
    out << "    \"domain_index\": " << di+1 << ",\n";
    if ( exts.size() >= 1 && (survived == "True" || is_naive)){
      out << "    \"files\": {";
      for (int ei = 0 ; ei < (int)exts.size(); ei++){
	  out << "\"" << exts[ei] << "\": " << "\"" << prefix << "_domain" << std::to_string(di+1) << "." << exts[ei] << "\"";
	  if (ei < (int)exts.size() - 1){
	    out << ",";
	  }
	}
	out << "},\n";
    }
    out << "    \"segments\": [\n";
    int domain_size = 0;
    std::vector<std::vector<std::string>> data_dom = data_for_json[di];
    for (int si = 0; si < dom.getNseg(); si++) {
      // [0]=segment_id, [1]=label_asym_id ("" if not applicable -- .pdb
      // input), [2]=auth_asym_id, [3]=label_seq from, [4]=label_seq to
      // ("" if not applicable), [5]=auth_seq from, [6]=auth_seq to,
      // [7]=sequence. See filterDomainStructure() above.
      std::vector<std::string>  data = data_dom[si];
      bool has_label = !data[3].empty();
      if (PDPParameters::VERBOSE){
	std::cout << "[DomainWriter.cpp] domainID="<< di << " segmentID=" << data[0] << " label_asym_id="<< data[1] << " auth_asym_id="<< data[2] << " label_seq=("<< data[3] << "-"<< data[4] << ") auth_seq=("<< data[5] << "-" << data[6] << ") sequence="<< data[7] << std::endl;
      }
      Segment& seg = dom.getSegmentAtPos(si);
      // True residue count, from 0-based internal array positions -- these
      // are always contiguous by construction (the array only ever holds
      // residues that exist), unlike the exported label/auth numbers,
      // which can have gaps (missing density, deliberate renumbering).
      int seg_size = seg.getTo() - seg.getFrom() + 1;
      domain_size += seg_size;

      bool use_auth = PDPParameters::USE_AUTH_PRIMARY || !has_label;
      const std::string& primary_from = use_auth ? data[5] : data[3];
      const std::string& primary_to   = use_auth ? data[6] : data[4];
      const std::string& primary_chain = use_auth ? data[2] : data[1];

      out << "      {\"segment_id\": " << data[0]
	  << ", \"chain\": \"" << primary_chain << "\""
          << ", \"from\": " << primary_from
          << ", \"to\": " << primary_to
	  << ", \"n_residue\": " << seg_size
	  << ", \"sequence\": \"" << data[7] << "\""
	  << ", \"auth_asym_id\": \"" << data[2] << "\""
	  << ", \"auth_seq_id\": {\"from\": " << data[5] << ", \"to\": " << data[6] << "}";
      if (has_label) {
	out << ", \"label_asym_id\": \"" << data[1] << "\""
	    << ", \"label_seq_id\": {\"from\": " << data[3] << ", \"to\": " << data[4] << "}";
      }
      out << "}";
      if (si < dom.getNseg() - 1) out << ",";
      out << "\n";
    }
    out << "    ],\n";
    out << "    \"n_residue\": " << domain_size << ",\n";
    out << "    \"survived_cleanup\": \"" << survived << "\"\n";
    out << "  }";
    if (ii + 1 < emitted_indices.size()) out << ",";
    out << "\n";
  }
  out << "]}\n";
}
