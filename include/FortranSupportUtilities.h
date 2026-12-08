#ifndef FORTRAN_SUPPORT_UTILITIES
#define FORTRAN_SUPPORT_UTILITIES
#include "MyHeaderInc.h"
int TestSupportUtilities();
bool ExtractParameter(const char * name, const char * tpl, const char * inp, bool bFixed, double * val, char ** name_list, int num_params);
bool WriteFixedFormat(FILE * pFile, double val, const char * fmt);
bool GetFixedFormatValAsStr(char * valStr, double val, char * fmt);
int GetMaxLineSize(FILE * pFile);
#endif //FORTRAN_SUPPORT_UTILITIES

