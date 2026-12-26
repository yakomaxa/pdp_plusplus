#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <memory>
#include <set>

#include "Structure.hpp"
#include "Atom.hpp"
#include "GetDistanceMatrix.hpp"
#include "PDPDistanceMatrix.hpp"
#include "CutDomain.hpp"
#include "ClusterDomains.hpp"
#include "ShortSegmentRemover.hpp"
#include "Domain.hpp"
#include "PDPParameters.hpp"
#include "SegmentComparator.hpp"
#include "DomainWriter.hpp"
#include "Version.hpp"

enum class DomainStage { NAIVE, REMOVED };

struct OutFlags {
  bool pdb          = false;
  bool cif          = false;
  bool pml          = false;
  bool json         = false;
  bool fasta        = false;
  bool include_path = false;
};

static void resolveOriginalCoords(std::vector<Domain>& domains,
                                  std::vector<Atom>& ca) {
  for (Domain& dom : domains) {
    for (int j = 0; j < dom.getNseg(); j++) {
      Segment& seg = dom.getSegmentAtPos(j);
      seg.setFromOrg(ca[seg.getFrom()].getIndexOrg());
      seg.setToOrg(ca[seg.getTo()].getIndexOrg());
      seg.setChain(ca[seg.getTo()].getChain());
      seg.setChainId(ca[seg.getTo()].getChainId());
      seg.setAuthFromOrg(ca[seg.getFrom()].getAuthIndexOrg());
      seg.setAuthToOrg(ca[seg.getTo()].getAuthIndexOrg());
      seg.setAuthChain(ca[seg.getTo()].getAuthChain());
    }
  }
}

static void mergeAdjacentSegments(std::vector<Domain>& domains) {
  for (Domain& dom : domains) {
    std::sort(dom.getSegments().begin(), dom.getSegments().end(), SegmentComparator());
    for (int i = 0; i < dom.getNseg() - 1; i++) {
      if (PDPParameters::VERBOSE) std::cout << dom.getSegmentAtPos(i) << "\n";
      Segment& cur  = dom.getSegmentAtPos(i);
      Segment& next = dom.getSegmentAtPos(i + 1);
      if (cur.getToOrg() == next.getFromOrg() - 1 && cur.getChain() == next.getChain()) {
        cur.setToOrg(next.getToOrg());
        cur.setTo(next.getTo());
        dom.addNseg(-1);
        if (PDPParameters::VERBOSE){
	  printf("[Main.cpp] Number of segments in this domain = %i\n", dom.getNseg());
	}
        for (int l = i + 1; l < dom.getNseg(); l++) {
          Segment& s = dom.getSegmentAtPos(l);
          Segment& t = dom.getSegmentAtPos(l + 1);
          s.setFromOrg(t.getFromOrg());
          s.setFrom(t.getFrom());
          s.setToOrg(t.getToOrg());
          s.setTo(t.getTo());
          s.setChain(t.getChain());
        }
        i--;
      }
    }
  }
}

static void printUsage(const char* prog, bool full = false) {
  std::cerr << "Usage: " << prog << " <input> [-o prefix] [-f pdb|cif|pml|json|fasta|all ...] [-s naive|removed] [--chain id ...] [--single-chain] [--include-path] [-v|-vv]\n";
  std::cerr << "  -v              print domain listing to stdout\n";
  std::cerr << "  -vv             print computation details to stdout (exclusive with -v)\n";
  std::cerr << "  --chain id ...  restrict processing to the given chain(s), interpreted\n";
  std::cerr << "                  under whichever scheme is active (see --use-auth/--use-label)\n";
  std::cerr << "  --single-chain  never merge domains across different chains\n";
  std::cerr << "  --include-path  include source file path in _pdp.source_path (CIF output)\n";
  std::cerr << "  --use-auth      use auth_seq_id/auth_asym_id for .cif input: --chain's ids,\n";
  std::cerr << "                  the convenience from/to fields, and .pml selections (default:\n";
  std::cerr << "                  label_seq_id/label_asym_id for all three; .pdb input always uses\n";
  std::cerr << "                  auth for all three regardless, this flag is a no-op there; JSON\n";
  std::cerr << "                  output always reports both schemes explicitly either way; CIF\n";
  std::cerr << "                  output is unaffected by either flag)\n";
  std::cerr << "  --use-label     explicit opposite of --use-auth (the default)\n";
  std::cerr << "  --version       print version info and exit\n";
  if (!full) {
    std::cerr << "  --helpfull      show advanced algorithm-tuning parameters\n";
    return;
  }
  std::cerr << "\nAdvanced algorithm-tuning parameters (defaults match the original PDP):\n";
  std::cerr << "  --cut-off-value <v>      decide to cut (default 0.50) [original PDP: -CUT]\n";
  std::cerr << "  --cut-off-value1 <v>     decide to combine (default 0.29) [original PDP: -CUT1]\n";
  std::cerr << "  --cut-off-value2 <v>     decide to double cut (default 0.44) [original PDP: -CUT2]\n";
  std::cerr << "  --cut-off-value1s <v>    decide to combine small domains (default 0.19) [original PDP: -CUT1S]\n";
  std::cerr << "  --cut-off-value1m <v>    decide to combine medium domains (default 0.21) [original PDP: -CUT1M]\n";
  std::cerr << "  --ends-margin <n>        min. margin from a non-terminal segment boundary for a candidate cut site (default 12)\n";
  std::cerr << "  --endsend-margin <n>     min. margin at the true chain terminus, single-chain input only (default 9)\n";
  std::cerr << "  --rg <v>                 size-scaling additive constant, de novo cut scoring (default 0.0)\n";
  std::cerr << "  --rg1 <v>                size-scaling additive constant, domain-merge scoring (default 1.0)\n";
  std::cerr << "  --td <v>                 size-scaling constant, de novo cut scoring (default 25.0)\n";
  std::cerr << "  --td1 <v>                size-scaling constant, domain-merge scoring (default 40.0)\n";
  std::cerr << "  --double-cut-bias <v>    margin a double cut must beat the best single cut by (default 0.05)\n";
  std::cerr << "  --max-size <n>           cap on domain size used in the max-contacts normalization (default 350)\n";
  std::cerr << "  --min-domain-length <n>  domains shorter than this are discarded (default 35)\n";
  std::cerr << "  --min-chain-length <n>   chains shorter than this are excluded entirely (default 3)\n";
  std::cerr << "  --min-struct-size <n>    structures with this many C-alpha atoms or fewer are skipped entirely (default 3)\n";
  std::cerr << "  (the -CUT* names above are the original PDP's own flag names, listed here only for reference; there is no separate short form in pdp++)\n";
}

// Minimal boundary-input validation: reject anything that isn't a finite,
// non-negative number. No further sanity-checking (e.g. CUT_OFF_VALUE1S <
// CUT_OFF_VALUE1M < CUT_OFF_VALUE1, or CUT_OFF_VALUE in [0,1]) is intentional --
// these are tuning knobs for a power-user tool, not validated against each
// other.
static bool parseNonNegativeFloat(const char* s, float& out) {
  char* end = nullptr;
  double v = std::strtod(s, &end);
  if (end == s || *end != '\0' || !std::isfinite(v) || v < 0) return false;
  out = (float)v;
  return true;
}

static bool parseNonNegativeInt(const char* s, int& out) {
  char* end = nullptr;
  long v = std::strtol(s, &end, 10);
  if (end == s || *end != '\0' || v < 0 || v > std::numeric_limits<int>::max()) return false;
  out = (int)v;
  return true;
}

int main(int argc, char* argv[]) {
  if (argc >= 2 && std::string(argv[1]) == "--helpfull") {
    printUsage(argv[0], true);
    return 0;
  }
  if (argc >= 2 && std::string(argv[1]) == "--version") {
    std::cout << "pdp++ " << PDP_GIT_VERSION << " (built " << PDP_BUILD_DATE << ")\n";
    return 0;
  }
  if (argc < 2 || argv[1][0] == '-') {
    printUsage(argv[0]);
    return 1;
  }

  const std::string filename = argv[1];
  std::string outprefix = "DOMAIN";
  OutFlags outflags;
  DomainStage outstage = DomainStage::REMOVED;
  int verbosity = 0;
  std::vector<std::string> chainIds;
  bool singleChainMode = false;

  for (int i = 2; i < argc; i++) {
    std::string arg = argv[i];
    if (arg == "-v" || arg == "-vv") {
      int level = (arg == "-vv") ? 2 : 1;
      if (verbosity != 0 && verbosity != level) {
        std::cerr << "-v and -vv are exclusive.\n";
        return 1;
      }
      verbosity = level;
    } else if (arg == "-o" && i + 1 < argc) {
      outprefix = argv[++i];
    } else if (arg == "-f") {
      int consumed = 0;
      while (i + 1 < argc && argv[i+1][0] != '-') {
        std::string fmt = argv[++i];
        consumed++;
        if      (fmt == "pdb")  outflags.pdb  = true;
        else if (fmt == "cif")  outflags.cif  = true;
        else if (fmt == "pml")  outflags.pml  = true;
        else if (fmt == "json") outflags.json = true;
	else if (fmt == "fasta") outflags.fasta = true;
        else if (fmt == "all")  outflags.pdb = outflags.cif = outflags.pml = outflags.json = true;
        else {
          std::cerr << "Unknown format '" << fmt << "'. Use pdb, cif, pml, json, or all.\n";
          return 1;
        }
      }
      if (consumed == 0) {
        std::cerr << "-f requires at least one format.\n";
        printUsage(argv[0]);
        return 1;
      }
    } else if (arg == "-s" && i + 1 < argc) {
      std::string stage = argv[++i];
      if (stage == "naive")        outstage = DomainStage::NAIVE;
      else if (stage == "removed") outstage = DomainStage::REMOVED;
      else {
        std::cerr << "Unknown stage '" << stage << "'. Use naive or removed.\n";
        return 1;
      }
    } else if (arg == "--chain") {
      int consumed = 0;
      while (i + 1 < argc && argv[i+1][0] != '-') {
        chainIds.push_back(argv[++i]);
        consumed++;
      }
      if (consumed == 0) {
        std::cerr << "--chain requires at least one chain id.\n";
        printUsage(argv[0]);
        return 1;
      }
    } else if (arg == "--single-chain") {
      singleChainMode = true;
    } else if (arg == "--include-path") {
      outflags.include_path = true;
    } else if (arg == "--use-auth") {
      PDPParameters::USE_AUTH_PRIMARY = true;
    } else if (arg == "--use-label") {
      PDPParameters::USE_AUTH_PRIMARY = false;
    } else if (arg == "--helpfull") {
      printUsage(argv[0], true);
      return 0;
    } else if (arg == "--version") {
      std::cout << "pdp++ " << PDP_GIT_VERSION << " (built " << PDP_BUILD_DATE << ")\n";
      return 0;
    } else if (arg == "--cut-off-value" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::CUT_OFF_VALUE)) {
        std::cerr << "--cut-off-value requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--cut-off-value1" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::CUT_OFF_VALUE1)) {
        std::cerr << "--cut-off-value1 requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--cut-off-value2" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::CUT_OFF_VALUE2)) {
        std::cerr << "--cut-off-value2 requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--cut-off-value1s" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::CUT_OFF_VALUE1S)) {
        std::cerr << "--cut-off-value1s requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--cut-off-value1m" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::CUT_OFF_VALUE1M)) {
        std::cerr << "--cut-off-value1m requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--ends-margin" && i + 1 < argc) {
      if (!parseNonNegativeInt(argv[++i], PDPParameters::ENDS)) {
        std::cerr << "--ends-margin requires a non-negative integer.\n";
        return 1;
      }
    } else if (arg == "--endsend-margin" && i + 1 < argc) {
      if (!parseNonNegativeInt(argv[++i], PDPParameters::ENDSEND)) {
        std::cerr << "--endsend-margin requires a non-negative integer.\n";
        return 1;
      }
    } else if (arg == "--rg" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::RG)) {
        std::cerr << "--rg requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--rg1" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::RG1)) {
        std::cerr << "--rg1 requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--td" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::TD)) {
        std::cerr << "--td requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--td1" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::TD1)) {
        std::cerr << "--td1 requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--double-cut-bias" && i + 1 < argc) {
      if (!parseNonNegativeFloat(argv[++i], PDPParameters::DBL)) {
        std::cerr << "--double-cut-bias requires a non-negative number.\n";
        return 1;
      }
    } else if (arg == "--max-size" && i + 1 < argc) {
      if (!parseNonNegativeInt(argv[++i], PDPParameters::MAXSIZE)) {
        std::cerr << "--max-size requires a non-negative integer.\n";
        return 1;
      }
    } else if (arg == "--min-domain-length" && i + 1 < argc) {
      if (!parseNonNegativeInt(argv[++i], PDPParameters::MIN_DOMAIN_LENGTH)) {
        std::cerr << "--min-domain-length requires a non-negative integer.\n";
        return 1;
      }
    } else if (arg == "--min-chain-length" && i + 1 < argc) {
      if (!parseNonNegativeInt(argv[++i], PDPParameters::MIN_CHAIN_LENGTH)) {
        std::cerr << "--min-chain-length requires a non-negative integer.\n";
        return 1;
      }
    } else if (arg == "--min-struct-size" && i + 1 < argc) {
      if (!parseNonNegativeInt(argv[++i], PDPParameters::MIN_STRUCT_SIZE)) {
        std::cerr << "--min-struct-size requires a non-negative integer.\n";
        return 1;
      }
    } else {
      std::cerr << "Unknown argument: " << arg << "\n";
      printUsage(argv[0]);
      return 1;
    }
  }

  PDPParameters::VERBOSE = (verbosity >= 2);
  PDPParameters::SINGLE_CHAIN_MODE = singleChainMode;
  std::set<std::string> chainFilter(chainIds.begin(), chainIds.end());

  if (PDPParameters::VERBOSE) printf("[Main.cpp] ---------Reading structure\n");
  std::unique_ptr<Structure> s_ptr;
  try {
    s_ptr = std::make_unique<Structure>(filename, chainFilter);
  } catch (const std::exception& e) {
    std::cerr << argv[0] << ": error while reading structure '" << filename << "': " << e.what() << "\n";
    return 1;
  }
  Structure& s = *s_ptr;

  const bool tooSmall = (s.numResidues <= PDPParameters::MIN_STRUCT_SIZE);
  if (tooSmall && verbosity >= 1){
    std::cout << "[Main.cpp] PDP found input file " <<  argv[1] << " has C-alpha atoms less than or equal to " << PDPParameters::MIN_STRUCT_SIZE << "; no domains will be reported." << std::endl;
  }

  if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Reading structure Done\n");

  std::vector<Domain> domains;
  std::vector<Domain> naive_domains;
  std::vector<std::string> chainsProcessed;

  if (!tooSmall) {
    PDPParameters param;
    param.setMAXLEN(s.numResidues);

    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Get Repr atoms\n");
    std::vector<Atom> ca = s.getRepresentativeAtomArray();

    if (!chainIds.empty()) {
      chainsProcessed = chainIds;
    } else {
      std::set<std::string> seenChainNames;
      for (Atom& a : ca) {
        if (seenChainNames.insert(a.getChain()).second) {
          chainsProcessed.push_back(a.getChain());
        }
      }
    }

    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Get Repr atoms Done\n");
    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------distMat creation\n");
    PDPDistanceMatrix pdpMatrix = GetDistanceMatrix().getDistanceMatrix(ca);
    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------distMat creation Done\n");

    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Setting domain info\n");
    Domain dom;
    dom.setId("testDomain");
    dom.setSize((int)ca.size());
    dom.setNseg(1);
    dom.getSegmentAtPos(0).setFrom(0);
    dom.getSegmentAtPos(0).setTo((int)ca.size() - 1);
    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Setting domain info done\n");

    s.tailofchain.pop_back();
    std::vector<int> init_cutsites;
    for (int i : s.tailofchain) {
      if (PDPParameters::VERBOSE) printf("[Main.cpp] ADDING INITAIAL SITE%i\n", i);
      init_cutsites.push_back(i + 1);
    }

    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Initial splitting\n");
    CutValues val;
    CutDomain cutDomain(ca, pdpMatrix, init_cutsites);
    try {
      cutDomain.cutDomain(dom, pdpMatrix, val);
    } catch (const std::exception& e) {
      std::cerr << argv[0] << ": error while cutting domains: " << e.what() << "\n";
      return 1;
    }
    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Initial splitting done\n");

    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Clustering domains\n");
    domains = cutDomain.getDomains();
    domains = ClusterDomains::cluster(domains, pdpMatrix, ca);
    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Clustering domains Done\n");

    resolveOriginalCoords(domains, ca);

    if (verbosity >= 1) listdomains(domains);

    mergeAdjacentSegments(domains);

    if (PDPParameters::VERBOSE) listdomains(domains);
    if (outflags.pml) listdomains(domains, outprefix + "_naive.pml");

    naive_domains = domains;

    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Cleanup\n");
    ShortSegmentRemover::cleanup(domains);
    if (PDPParameters::VERBOSE) printf("[Main.cpp]---------Cleanup Done\nFINAL!!\n");
    if (PDPParameters::VERBOSE) listdomains(domains);
    if (outflags.pml) listdomains(domains, outprefix + "_removed.pml");
  } else {
    if (!chainIds.empty()) {
      chainsProcessed = chainIds;
    } else if (!s.structure.models.empty()) {
      std::set<std::string> seenChainNames;
      for (gemmi::Chain& chain : s.structure.models[0].chains) {
        if (seenChainNames.insert(chain.name).second) {
          chainsProcessed.push_back(chain.name);
        }
      }
    }
    if (outflags.pml) {
      listdomains(domains, outprefix + "_naive.pml");
      listdomains(domains, outprefix + "_removed.pml");
    }
  }

  //std::vector<Domain>& dump_domains = (outstage == DomainStage::NAIVE) ? naive_domains : domains;
  bool is_naive = (outstage == DomainStage::NAIVE);
  std::vector<std::string> formats;
  if (outflags.pdb){
    formats.push_back("PDB");
  }  
  if (outflags.cif){
    formats.push_back("CIF");
      }
  if (outflags.fasta){ // define fasta later
    formats.push_back("FASTA");
  }
  if (outflags.json){
    formats.push_back("JSON");
  }
  if (formats.size()>0){
    try {
      writeDomainFiles(domains, naive_domains, s, outprefix, formats, filename, is_naive, outflags.include_path, chainsProcessed, singleChainMode);
    } catch (const std::exception& e) {
      std::cerr << argv[0] << ": error while writing output (prefix '" << outprefix << "'): " << e.what() << "\n";
      return 1;
    }
  }

  return 0;
}
