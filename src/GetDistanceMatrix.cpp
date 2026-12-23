#include <iostream>
#include <math.h>
#include "Group.hpp"
#include "Atom.hpp"
#include "PDPDistanceMatrix.hpp"
#include "PDPParameters.hpp"
#include "GetDistanceMatrix.hpp"

float getDistance(Atom atom1,Atom atom2);
float getDistance(Atom atom1,Atom atom2){
    float dist=0;
    float dx=0;
    float dy=0;
    float dz=0;
    
    dx = atom1.getX() - atom2.getX();
    dy = atom1.getY() - atom2.getY();
    dz = atom1.getZ() - atom2.getZ();
    
    dist = sqrt(dx*dx + dy*dy + dz*dz);
    
    return dist;
}


PDPDistanceMatrix GetDistanceMatrix::getDistanceMatrix(std::vector<Atom>& protein)
{
    
  float dx=0;
  float dy=0;
  float dz=0;
  
  // Padded by +5 beyond MAXLEN: the COND3/COND4 boundary checks below allow
  // j up to protein.size()-3 and protein.size()-4 respectively while still
  // indexing dist[...][j+3]/dist[...][j+4], which reaches exactly MAXLEN
  // (one past the last valid unpadded index) at the boundary. The padding
  // cells are never written to a nonzero value and are never read by any
  // code outside this function (all downstream consumers only index within
  // [0, protein.size())), so they just give those boundary reads a safe
  // zero instead of undefined behavior.
  std::vector<std::vector<int>> dist(PDPParameters::MAXLEN+5,
				     std::vector<int>(PDPParameters::MAXLEN+5));
  int i,j;
  float d,dt1,dt2,dt3,dt4;
  int nc=0;  

  if (PDPParameters::VERBOSE){
      std::cout << "[GetDistanceMatrix.cpp] protein.size() = " << protein.size() << " and PDPParameters::MAXLEN = " << PDPParameters::MAXLEN << std::endl; 
  }
  
  dt1=81;
  dt2=64;
  dt3=49;
  dt4=36;

  // INSPECTOR (inspector-executor pattern; see docs/inspector-executor-pattern.md).
  // This whole function is the one-time "inspector" pass: scan every residue
  // pair once and record which ones are actually close enough to matter.
  // Cut.cpp and ClusterDomains.cpp are the "executors" far downstream -- they
  // never rescan residue pairs themselves, they just walk the sparse lists
  // built here (iclose_raw/jclose_raw/nclose_raw below, and the tighter
  // iclose/jclose/nclose). Unlike an MD neighbor list, this never goes stale
  // and is never rebuilt: the structure doesn't move during a run, so one
  // inspector pass is valid for the whole computation.
  // counter loop to count loosest contacts
  for(i=0; i < (int)protein.size(); i++) {
    Atom ca1 = protein.at(i);
    for(j=i; j < (int)protein.size(); j++) {
      Atom ca2 = protein.at(j);          
      dx = ca1.getX() - ca2.getX();
      dy = ca1.getY() - ca2.getY();
      dz = ca1.getZ() - ca2.getZ();	
      d = dx*dx + dy*dy + dz*dz;
      if(d<dt1) {
	nc++;
      }
      dist[i][j]=0;
      dist[j][i]=0;       
    }
  }

  // allocate vector based on the number of contacts
  std::vector<int> iclose(nc);
  std::vector<int> jclose(nc);  
  std::vector<int> iclose_raw(nc);
  std::vector<int> jclose_raw(nc);

  int nclose_raw=0;
  int nclose=0;

  // make dist (not distance but contacts although...) matrix
  for(i=0; i < (int)protein.size(); i++) {
    Atom ca1 = protein.at(i);
    std::string  chain1 = protein.at(i).getChain();
    for(j=i; j < (int)protein.size(); j++) {
      std::string  chain2 = protein.at(j).getChain();
      Atom ca2 = protein.at(j);          
      dx = ca1.getX() - ca2.getX();
      dy = ca1.getY() - ca2.getY();
      dz = ca1.getZ() - ca2.getZ();	
      d = dx*dx + dy*dy + dz*dz;
      if(d<dt1){
	iclose_raw[nclose_raw]=i;
	jclose_raw[nclose_raw]=j;
	nclose_raw++;
	dist[i][j]=1;
	dist[j][i]=1;			
	if(d<dt2) {
	  dist[i][j]=2;
	  dist[j][i]=2;	  
	  if(j-i>35 || (chain1!=chain2)){
	    iclose[nclose]=i;
	    jclose[nclose]=j;
	    nclose++;
	  }
	  if(d<dt3) {
	    dist[i][j]=4;
	    dist[j][i]=4;
	    if(d<dt4) {
	      dist[i][j]=6;
	      dist[j][i]=6;
	    }
	  }
	}
      }
    }
  }

  // K.S. I think this part needs better range check or we need to verify current does not touch indexes out of range... 2025-Dec-06.
  for(int i=1;i<(int)protein.size();i++) {
    for(int j=i;j<(int)protein.size()-1;j++) {	
      if(dist[i][j]>=2&&j-i>5) {
	if((dist[i-1][j-1]>=2&&dist[i+1][j+1]>=2)||(dist[i-1][j+1]>=2&&dist [i+1][j-1]>=2))  {
	  dist[i][j]+=4;
	  dist[j][i]+=4;
	  if (PDPParameters::VERBOSE){
	    printf("[GetDistanceMatrix.cpp] RANGE CHECK around i=%d j=%d\n",i,j);
	    printf("[GetDistanceMatrix.cpp] COND1: i=%d j=%d dist=%d\n",i,j,dist[i][j]);
	    printf("[GetDistanceMatrix.cpp] COND1_diff1: i-1=%d j-1=%d dist=%d\n",i-1,j-1,dist[i-1][j-1]);
	    printf("[GetDistanceMatrix.cpp] COND1_diff2: i+1=%d j+1=%d dist=%d\n",i+1,j+1,dist[i+1][j+1]);
	    printf("[GetDistanceMatrix.cpp] COND1_diff3: i-1=%d j+1=%d dist=%d\n",i-1,j+1,dist[i-1][j+1]);
	    printf("[GetDistanceMatrix.cpp] COND1_diff4: i+1=%d j-1=%d dist=%d\n",i+1,j-1,dist[i+1][j-1]);
					    
	    //	    [i-1][j-1]
	    //	    [i+1][j+1]
	    //	    [i-1][j+1]
	    //	    [i+1][j-1]
	    //	    printf("")
	  }
	}
	else if(i>2&&j<(int)protein.size()-2) {
	  if((dist[i-3][j-3]>=1&&dist[i+3][j+3]>=1)||(dist[i-3][j+3]>=1&&dist[i+3][j-3]>=1)) {
	    dist[i][j]+=4;
	    dist[j][i]+=4;
	    if (PDPParameters::VERBOSE){
	      printf("[GetDistanceMatrix.cpp] RANGE CHECK around i=%d j=%d\n",i,j);
	      printf("[GetDistanceMatrix.cpp] COND3: %d %d %d\n",i,j,dist[i][j]);
	      printf("[GetDistanceMatrix.cpp] COND3_diff1: i-3=%d j-3=%d dist=%d\n",i-3,j-3,dist[i-3][j-3]);
	      printf("[GetDistanceMatrix.cpp] COND3_diff2: i+3=%d j+3=%d dist=%d\n",i+3,j+3,dist[i+3][j+3]);
	      printf("[GetDistanceMatrix.cpp] COND3_diff3: i-3=%d j+3=%d dist=%d\n",i-3,j+3,dist[i-3][j+3]);
	      printf("[GetDistanceMatrix.cpp] COND3_diff4: i+3=%d j-3=%d dist=%d\n",i+3,j-3,dist[i+3][j-3]);
	    }
	  }
	  else if(i>3&&j<(int)protein.size()-3) {
	    if(((dist[i-3][j-3]>=1||dist[i-3][j-4]>=1||dist[i-4][j-3]>=1||dist[i-4][j-4]>=1)&&
		(dist[i+4][j+4]>=1||dist[i+4][j+3]>=1||dist[i+3][j+3]>=1||dist[i+3] [j+4]>=1))
	       ||((dist[i-4][j+4]>=1||dist[i-4][j+3]>=1||dist[i-3][j+4]>=1||dist[i-3][j+3]>=1)&&
		  (dist[i+4][j-4]>=1||dist[i+4][j-3]>=1||dist[i+3][j-4]>=1||dist[i+3][j-3]>=1))) {
	      dist[i][j]+=4;
	      dist[j][i]+=4;
	      if (PDPParameters::VERBOSE){
		printf("[GetDistanceMatrix.cpp] RANGE CHECK around i=%d j=%d\n",i,j);
		printf("[GetDistanceMatrix.cpp] COND4: i=%d j=%d dist=%d\n",i,j,dist[i][j]);
		printf("[GetDistanceMatrix.cpp] COND4_diff1: i-3=%d j-3=%d dist=%d\n",i-3,j-3,dist[i-3][j-3]);
		printf("[GetDistanceMatrix.cpp] COND4_diff2: i-3=%d j-4=%d dist=%d\n",i-3,j-4,dist[i-3][j-4]);
		printf("[GetDistanceMatrix.cpp] COND4_diff3: i-4=%d j-3=%d dist=%d\n",i-4,j-3,dist[i-4][j-3]);
		printf("[GetDistanceMatrix.cpp] COND4_diff4: i-4=%d j-4=%d dist=%d\n",i-4,j-4,dist[i-4][j-4]);

		printf("[GetDistanceMatrix.cpp] COND4_diff5: i+4=%d j+4=%d dist=%d\n",i+4,j+4,dist[i+4][j+4]);
		printf("[GetDistanceMatrix.cpp] COND4_diff6: i+4=%d j+3=%d dist=%d\n",i+4,j+3,dist[i+4][j+3]);
		printf("[GetDistanceMatrix.cpp] COND4_diff7: i+3=%d j+3=%d dist=%d\n",i+3,j+3,dist[i+3][j+3]);
		printf("[GetDistanceMatrix.cpp] COND4_diff8: i+3=%d j+4=%d dist=%d\n",i+3,j+4,dist[i+3][j+4]);

		printf("[GetDistanceMatrix.cpp] COND4_diff9: i-4=%d j-4=%d dist=%d\n",i-4,j+4,dist[i-4][j+4]);
		printf("[GetDistanceMatrix.cpp] COND4_diff10: i-4=%d j+3=%d dist=%d\n",i-4,j+3,dist[i-4][j+3]);
		printf("[GetDistanceMatrix.cpp] COND4_diff11: i-3=%d j+4=%d dist=%d\n",i-3,j+4,dist[i-3][j+4]);
		printf("[GetDistanceMatrix.cpp] COND4_diff12: i-3=%d j+3=%d dist=%d\n",i-3,j+3,dist[i-3][j+3]);


		printf("[GetDistanceMatrix.cpp] COND4_diff13: i+4=%d j-4=%d dist=%d\n",i+4,j-4,dist[i+4][j-4]);
		printf("[GetDistanceMatrix.cpp] COND4_diff14: i+4=%d j-3=%d dist=%d\n",i+4,j-3,dist[i+4][j-3]);
		printf("[GetDistanceMatrix.cpp] COND4_diff15: i+3=%d j-4=%d dist=%d\n",i+3,j-4,dist[i+3][j-4]);
		printf("[GetDistanceMatrix.cpp] COND4_diff16: i+3=%d j-3=%d dist=%d\n",i+3,j-3,dist[i+3][j-3]);

	       
	      }
	    }	     
	  }
	}
      }
    }
  }
  // Package up the inspector's output (PDPDistanceMatrix) and hand it to the
  // executors (Cut.cpp, ClusterDomains.cpp) -- see docs/inspector-executor-pattern.md.
  PDPDistanceMatrix matrix;
  matrix.setNclose(nclose);
  matrix.setIclose(iclose);
  matrix.setJclose(jclose);
  
  matrix.setNclose_raw(nclose_raw);
  matrix.setIclose_raw(iclose_raw);
  matrix.setJclose_raw(jclose_raw);
  
  matrix.setDist(dist);
  return matrix;
}


