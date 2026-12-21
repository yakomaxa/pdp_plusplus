//
//  Structure.hpp
//  PDP_translate
//
//  Created by Koya Sakuma on 2023/03/23.
//

#ifndef Structure_hpp
#define Structure_hpp

#include <stdio.h>
#include <vector>
#include <string>
#include <set>
#include <zlib.h>

#include "Atom.hpp"
#include "./gemmi/mmread.hpp"
#include "./gemmi/gz.hpp"
#include "./gemmi/cif.hpp"
#include "./gemmi/util.hpp"
#include <gemmi/to_mmcif.hpp>

bool is_integer(const std::string& s);

class Structure{
private:

public:
    gemmi::Structure structure;
    int numResidues;
    std::vector<std::vector<std::string>> pdp_rows;
    std::set<std::string> chainFilter;
    Structure(std::string filename, const std::set<std::string>& chainFilter = {});
    std::vector<Atom> getRepresentativeAtomArray();
    std::vector<int> tailofchain;
};

#endif /* Structure_hpp */
