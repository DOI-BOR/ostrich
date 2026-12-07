#ifndef SUPER_MUSE_UTILITY_H
#define SUPER_MUSE_UTILITY_H

#include "MyHeaderInc.h"

// forward decs
class SuperMUSE;
class ModelABC;

bool IsSuperMUSE();
void EnableSuperMUSE();
void DisableSuperMUSE();
SuperMUSE * GetSuperMusePtr();
void InitSuperMUSE(FILE * pFile, ModelABC * pModel);
void DestroySuperMUSE();
void WriteSuperMuseSetupToFile(FILE * pFile);
void CleanSuperMUSE();

#endif /* SUPER_MUSE_UTILITY_H */

