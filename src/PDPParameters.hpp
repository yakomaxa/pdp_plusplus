#ifndef PDPPARAMETERS_H
#define PDPPARAMETERS_H
#include <string>
class PDPParameters {
public:

    static int maxIndex ;
  
    static const int MAXSIZE;
    static int MAXLEN ;
    static const int MAXDOM ;
    static const int MAX_CUTS ;
    static const int MIN_DOMAIN_LENGTH;
    static const int ENDS;
    static const int ENDSEND;
    static const float RG1;
    static const float RG;
    static const float TD1;
    static const float TD;
    static const float DBL;
    static const int MAXCONT;

    static const float CUT_OFF_VALUE; /* decide to cut */
    static const float CUT_OFF_VALUE1; /* decide to combine */
    static const float CUT_OFF_VALUE2; /* decide to double cut */
    static const float CUT_OFF_VALUE1S; /* decide to combine small domains */
    static const float CUT_OFF_VALUE1M; /* decide to combine medium domains */

    static const int MIN_CHAIN_LENGTH;
    static const int MIN_STRUCT_SIZE;
    static std::string INPUT_FILETYPE;
  
    static bool VERBOSE;
    static bool SINGLE_CHAIN_MODE;


  void setMAXLEN(int maxlen);
};

#endif /* PDPPARAMETERS_H */

