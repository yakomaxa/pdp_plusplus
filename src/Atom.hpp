#ifndef ATOM_HPP
#define ATOM_HPP

#include <stdio.h>
#include <string>

class Atom {
private:
  float x, y, z;
  std::string chain;
  std::string residue;
  int indexorg;
  int chainid;
  // Always the auth_asym_id/auth_seq_id, regardless of input type -- unlike
  // chain/indexorg above, which hold whichever scheme (label for .cif, auth
  // for .pdb) the rest of the pipeline's internal matching logic is keyed
  // to. For .pdb input these are identical to chain/indexorg; for .cif
  // input they're the complementary auth-side values alongside the
  // label-side ones already in chain/indexorg. Reporting-only -- never used
  // for residue matching.
  std::string authChain;
  int authIndexOrg;

public:
    Atom();
    ~Atom();
    void setX(float x);
    void setY(float y);
    void setZ(float z);
    float getX() ;
    float getY() ;
    float getZ() ;
  
    void setChain(std::string chain) ;
    std::string getChain() ;

    void setResidue(std::string residue) ;
    std::string getResidue() ;

    void setChainId(int chainid) ;
    int getChainId() ;

    void setIndexOrg(int resi) ;
    int getIndexOrg() ;

    void setAuthChain(std::string chain) ;
    std::string getAuthChain() ;
    void setAuthIndexOrg(int resi) ;
    int getAuthIndexOrg() ;
};

#endif

