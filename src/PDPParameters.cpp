#include "PDPParameters.hpp"


int PDPParameters::maxIndex=0;

int PDPParameters::MAXSIZE = 350;
int PDPParameters::MAXLEN = 20000;
int PDPParameters::MIN_DOMAIN_LENGTH = 35;
int PDPParameters::ENDS = 12 ;
int PDPParameters::ENDSEND = 9;
float PDPParameters::RG1 = 1.0f;
float PDPParameters::RG = 0.0f;
float PDPParameters::TD1 = 40.f;
float PDPParameters::TD = 25.f;
float PDPParameters::DBL = .05f;
float PDPParameters::CUT_OFF_VALUE = .50f;
float PDPParameters::CUT_OFF_VALUE1 = .29f;
float PDPParameters::CUT_OFF_VALUE2 = .44f;
float PDPParameters::CUT_OFF_VALUE1S = .19f;
float PDPParameters::CUT_OFF_VALUE1M = .21f;
int PDPParameters::MIN_CHAIN_LENGTH = 3;
int PDPParameters::MIN_STRUCT_SIZE = 3;
std::string PDPParameters::INPUT_FILETYPE;
bool PDPParameters::VERBOSE = false;
bool PDPParameters::SINGLE_CHAIN_MODE = false;
bool PDPParameters::USE_AUTH_PRIMARY = false;

void PDPParameters::setMAXLEN(int MAXLEN){
  this->MAXLEN = MAXLEN;
}
