//
//  Structure.cpp
//  PDP_translate
//
//  Created by Koya Sakuma on 2023/03/23.
//
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include "Structure.hpp"
#include "PDPParameters.hpp"

bool is_integer(const std::string& s) {
    if (s.empty()) return false;
    size_t start = (s[0] == '-') ? 1 : 0;
    if (start == 1 && s.size() == 1) return false;
    return std::all_of(s.begin() + start, s.end(), [](unsigned char c) {
        return std::isdigit(c);
    });
}

// Picks exactly one atom named `name` from `residue`, even when alternate
// locations (altloc) duplicate it. Preference: an atom with no altloc set
// (the unambiguous case) wins outright; otherwise the alphabetically
// earliest altloc present for this atom wins (A before B before C, ...),
// since a hand-edited/truncated file may only carry a later letter (e.g.
// only "B") for some residues while carrying "A" for others.
static const gemmi::Atom* pickAtomByAltloc(const gemmi::Residue& residue,
                                            const std::string& name,
                                            gemmi::El el) {
  const gemmi::Atom* best = nullptr;
  for (const gemmi::Atom& atom : residue.atoms) {
    if (atom.name != name || atom.element != el) continue;
    if (atom.altloc == '\0') return &atom;
    if (best == nullptr || atom.altloc < best->altloc) best = &atom;
  }
  return best;
}

// --chain matches label_asym_id (each subchain's own id) by default on
// .cif input, or auth_asym_id (chain.name) if --use-auth was given --
// same scheme PDPParameters::USE_AUTH_PRIMARY already drives for output
// reporting, so --chain and the reported numbering always agree even
// with no flags given at all. .pdb input has no label scheme, so it's
// always auth_asym_id there regardless (see filterByLabel's callers).
// In label mode, a match on ANY of a chain's subchains includes the
// WHOLE chain, keeping --chain's "select a whole chain" contract
// regardless of which scheme picked it.
static bool chainMatchesFilter(gemmi::Chain& chain,
                                const std::set<std::string>& chainFilter,
                                bool filterByLabel) {
  if (chainFilter.empty()) return true;
  if (filterByLabel) {
    for (gemmi::ResidueSpan& sub : chain.subchains()) {
      if (chainFilter.count(sub.subchain_id())) return true;
    }
    return false;
  }
  return chainFilter.count(chain.name) > 0;
}

static std::vector<std::vector<std::string>> extractPdpRows(
    const gemmi::cif::Document& doc) {
  static const int PDP_TAG_COUNT = 9;
  std::vector<std::vector<std::string>> rows;
  if (doc.blocks.empty()) return rows;
  gemmi::cif::Column col =
      const_cast<gemmi::cif::Block&>(doc.blocks[0]).find_loop("_pdp.ordinal");
  if (!col) return rows;
  const gemmi::cif::Loop* loop = col.get_loop();
  if (!loop || (int)loop->tags.size() != PDP_TAG_COUNT) return rows;
  int w = PDP_TAG_COUNT;
  for (int i = 0; i + w <= (int)loop->values.size(); i += w)
    rows.emplace_back(loop->values.begin() + i, loop->values.begin() + i + w);
  return rows;
}

Structure::Structure(std::string filename, const std::set<std::string>& chainFilter){
  this->chainFilter = chainFilter;
  gemmi::MaybeGzipped inputfile(filename);
  gemmi::CoorFormat infileformat = gemmi::coor_format_from_ext(inputfile.basepath());
  if(infileformat == gemmi::CoorFormat::Mmcif || infileformat == gemmi::CoorFormat::Mmjson){
    this->structure = gemmi::read_structure(inputfile, infileformat);
    gemmi::cif::Document doc = gemmi::make_mmcif_document(this->structure);
    this->pdp_rows = extractPdpRows(doc);
    PDPParameters::INPUT_FILETYPE="pdbx";
  }else if(infileformat == gemmi::CoorFormat::Pdb){
    this->structure = gemmi::read_structure(inputfile, gemmi::CoorFormat::Pdb);
    PDPParameters::INPUT_FILETYPE="pdb";    
  }
  if (PDPParameters::VERBOSE){
    std::cout << "[Structure.cpp] The input file type was recognized as " << PDPParameters::INPUT_FILETYPE << std::endl;
  }
 
  bool filterByLabel = (PDPParameters::INPUT_FILETYPE != "pdb") && !PDPParameters::USE_AUTH_PRIMARY;

  this->numResidues = 0;
  int n_model = 0;
  std::set<std::string> seenIds;
  for (gemmi::Model& model : this->structure.models){
    n_model += 1;
    if (n_model > 1){
      break;
    }
    for (gemmi::Chain& chain : model.chains) {
      if (!chainMatchesFilter(chain, this->chainFilter, filterByLabel)){
	continue;
      }
      for (gemmi::ResidueSpan& sub : chain.subchains()){
	std::string sub_id = sub.subchain_id();
	seenIds.insert(filterByLabel ? sub_id : chain.name);
	if ( sub.length() <= PDPParameters::MIN_CHAIN_LENGTH){
	  if (PDPParameters::VERBOSE){
	    std::cout << "[Structure.cpp]: Subchain " << sub_id << " was skipped as it's shorter than or equal to " << PDPParameters::MIN_CHAIN_LENGTH << std::endl;
	  }	  
	  continue;
	}

	//int resi = 1;
	int num_calpha_of_chain = 0;
	for (gemmi::Residue& residue : sub) {
	  if (pickAtomByAltloc(residue, "CA", gemmi::El::C) != nullptr){
	    num_calpha_of_chain += 1;
	  }
	}
	if (num_calpha_of_chain <= PDPParameters::MIN_CHAIN_LENGTH){
	  if (PDPParameters::VERBOSE){
	    std::cout << "[Structure.cpp]: Subchain " << sub_id << " was not considered in residue counter as it's shorter than or equal to " << PDPParameters::MIN_CHAIN_LENGTH << std::endl;
	  }
	}else{
	  this->numResidues += num_calpha_of_chain;
	}
      }
    }
  }

  if (!this->chainFilter.empty()){
    std::string missing;
    for (const std::string& requested : this->chainFilter){
      if (!seenIds.count(requested)){
	if (!missing.empty()) missing += ", ";
	missing += requested;
      }
    }
    if (!missing.empty()){
      std::set<std::string> availableSet;
      for (gemmi::Model& model : this->structure.models){
	for (gemmi::Chain& chain : model.chains){
	  if (filterByLabel){
	    for (gemmi::ResidueSpan& sub : chain.subchains()){
	      availableSet.insert(sub.subchain_id());
	    }
	  }else{
	    availableSet.insert(chain.name);
	  }
	}
	break;
      }
      std::string available;
      for (const std::string& name : availableSet){
	if (!available.empty()) available += ", ";
	available += name;
      }
      std::string scheme = filterByLabel ? "label_asym_id" : "auth_asym_id";
      throw std::runtime_error("chain '" + missing + "' not found as " + scheme + " (available: " + available + ")");
    }
  }
};

std::vector<Atom> Structure::getRepresentativeAtomArray(){
  bool filterByLabel = (PDPParameters::INPUT_FILETYPE != "pdb") && !PDPParameters::USE_AUTH_PRIMARY;
  std::vector<Atom> Atoms(this->numResidues);
  int index=-1;
  int resi=0;
  int chainid=0;
  int maxindex=0;
  int n_model = 0;
  for (gemmi::Model& model : this->structure.models){
    n_model += 1;
    if (n_model > 1){
      break;
    }
    for (gemmi::Chain& chain : model.chains) {
      if (!chainMatchesFilter(chain, this->chainFilter, filterByLabel)){
	continue;
      }
      for (gemmi::ResidueSpan& sub : chain.subchains()){
	if (sub.length() <= PDPParameters::MIN_CHAIN_LENGTH){
	  continue;
	}
	std::string sub_id = sub.subchain_id();
	int num_calpha_of_chain = 0;
	for (gemmi::Residue& residue : sub) {
	  if (pickAtomByAltloc(residue, "CA", gemmi::El::C) != nullptr){
	    num_calpha_of_chain += 1;
	  }
	}
	if (num_calpha_of_chain <= PDPParameters::MIN_CHAIN_LENGTH){
	  continue;
	}
	int chain_has_calpha = 0;
	for (gemmi::Residue& residue : sub) {
	  const gemmi::Atom* caAtom = pickAtomByAltloc(residue, "CA", gemmi::El::C);
	  if (caAtom != nullptr){
	    index += 1;
	    Atoms[index].setX(caAtom->pos.x);
	    Atoms[index].setY(caAtom->pos.y);
	    Atoms[index].setZ(caAtom->pos.z);
	    if (PDPParameters::INPUT_FILETYPE == "pdb"){
	      Atoms[index].setChain(chain.name);
	      resi=stoi(residue.seqid.str());
	    }else{
	      if (!is_integer(residue.label_seq.str()) || sub_id == ""){
		// deal with ill mmCIF. label_seq_id is not integer OR sub_id is blank -> do not assume it's a good mmCIF.
		if (PDPParameters::VERBOSE){
		  std::cout <<  "[Structure.cpp] Falling back to PDB-like read-mode as the input seems to be mmCIF but does not have label_(asym_id|seq_id) items. Maybe this is an mmCIF file generated from PDB file." << std::endl;
		  if(!is_integer(residue.label_seq.str())){
		    std::cout << "[Structure.cpp]: As label_seq =" <<  residue.label_seq.str() << " for the residue with residue.name=" << residue.name << " label_asym_id=" << sub_id << " and auth_asym_id=" << chain.name  <<  " seems not to be integer, residue.seqid = " << residue.seqid.str() << " is copied to label_seq (i.e. label_seq_id for subchain) and the process actually uses auth_label_id" << std::endl;
		  }
		  if (sub_id == ""){
		    std::cout << "[Structure.cpp]: As label_asym_id (subchain id in terms of gemmi) seems to be blank (=[" << sub_id << "]) so that we use auth_asym_id=" << chain.name  << std::endl;
		  }
		}
		// overwrite label_seq if label_seq_id is not integer
		if (!is_integer(residue.label_seq.str())){
		  residue.label_seq = stoi(residue.seqid.str()) ;
		}
		// use auth_seq_id instead
		resi = stoi(residue.seqid.str()) ;
		Atoms[index].setChain(chain.name);
	      }else{
		// Here's the actual logic for well-written mmCIF.
		Atoms[index].setChain(sub_id);
		resi=stoi(residue.label_seq.str());
	      }
	    }

	    Atoms[index].setIndexOrg(resi);
	    // Always the auth side, regardless of which scheme drove `resi`
	    // above -- chain.name is auth_asym_id and residue.seqid is
	    // auth_seq_id in every branch, gemmi convention.
	    Atoms[index].setAuthChain(chain.name);
	    Atoms[index].setAuthIndexOrg(stoi(residue.seqid.str()));
	    Atoms[index].setChainId(chainid);
	    Atoms[index].setResidue(residue.name);
	    if (PDPParameters::VERBOSE){
	      std::cout  << "[Structure.cpp] " << index << "-th Representative atom coordinate was taken from: chain = [" <<  Atoms[index].getChain() << "] Residue number (label or auth) = [" << Atoms[index].getIndexOrg() << "] Internally assigned chainID = ["<< Atoms[index].getChainId()  << "] Residue name = [" << Atoms[index].getResidue() << "]" <<  std::endl;
	    }
	    if (maxindex < index){
	      maxindex = index;
	    }
	    chain_has_calpha = 1;

	    const gemmi::Atom* cbAtom = pickAtomByAltloc(residue, "CB", gemmi::El::C);
	    if (cbAtom != nullptr){
	      if (PDPParameters::VERBOSE){
		std::cout  << "[Structure.cpp] " << index << "-th Representative atom coordinate was updated to C-beta from: chain = [" <<  Atoms[index].getChain() << "] Residue number (label or auth) = [" << Atoms[index].getIndexOrg() << "] Internally assigned chainID = ["<< Atoms[index].getChainId()  << "] Residue name = [" << Atoms[index].getResidue() << "]" <<  std::endl;
	      }
	      Atoms[index].setX(cbAtom->pos.x);
	      Atoms[index].setY(cbAtom->pos.y);
	      Atoms[index].setZ(cbAtom->pos.z);
	    }
	  }
	}
	if (chain_has_calpha==1){
	  if (PDPParameters::VERBOSE){
	    std::cout  << "[Structure.cpp] Adding internal residue id = [" << index << "] to the list of forced cut sites." << std::endl;
	  }
	  this->tailofchain.push_back(index);
	  chainid++;
	}
      }
    }
  }
  PDPParameters::maxIndex = maxindex;
  return Atoms;
};
