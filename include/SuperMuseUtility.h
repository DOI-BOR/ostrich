/******************************************************************************
File      : SuperMuseUtility.h
Author    : L. Shawn Matott
Copyright : 2007, L. Shawn Matott

This file contains a c-style interface to the global SuperMUSE instance.

Version History
07-16-07    lsm   Created.
******************************************************************************/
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

