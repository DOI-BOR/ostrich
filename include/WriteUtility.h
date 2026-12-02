/******************************************************************************
File      : WriteUtility.h
Author    : L. Shawn Matott
Copyright : 2004, L. Shawn Matott

This file provides a unifying interface for the various algorithms to write output
both to file and to stdout.

Version History
03-08-04    lsm   created
08-11-04    lsm   upped version, added date and time of build, added PATO and
                  algorithm metrics support
01-28-05    lsm   Added support for tracking algorithm status (used in 
                  grid-computing). Added WriteGrid()
01-01-07    lsm   upped version, added support for ModelABC
******************************************************************************/
#ifndef WRITE_UTILITY_H
#define WRITE_UTILITY_H

#include "MyHeaderInc.h"
#include "ParameterGroup.h"

// forward decs
class ModelABC;
class AlgorithmABC;
class AlgorithmABC2;

void WritePreciseNumber(FILE * pOut, double x);
void WriteDisclaimer(FILE * pFile);
void WriteSetup(ModelABC * pModel, const char * algStr);
void WriteSetupToFile(FILE * pFile, ModelABC * pModel, const char * algStr);
void WriteSetupNoDisclaimer(ModelABC * pModel, const char * algStr);

void WriteBanner(ModelABC * pModel, const char * pBef, const char * pAft);
void WriteBannerToFile(FILE * pFile, ModelABC * pModel, const char * pBef, const char * pAft);

void WriteMultiObjRecord(ModelABC * pModel, int iter, ArchiveStruct * pArch, double dx);
void WriteMultiObjRecordToFile(FILE * pFile, ModelABC * pModel, int iter, ArchiveStruct * pArch, double dx);

void WriteRecord(ModelABC * pModel, int iter, double fx, double dx);
void WriteRecordToFile(FILE * pFile, ModelABC * pModel, int iter, double fx, double dx);
void WriteStatus(StatusStruct * pStatus);

void WriteMultiObjOptimal(ModelABC * pModel, ArchiveStruct * pNonDom, ArchiveStruct * pDom);
void WriteMultiObjOptimalToFile(FILE * pFile, ModelABC * pModel, ArchiveStruct * pNonDom, ArchiveStruct * pDom);

void WriteOptimal(ModelABC * pModel, double fx);
void WriteOptimalToFile(FILE * pFile, ModelABC * pModel, double fx);
void WriteOptimalToFileWithGroup(FILE* pFile, ParameterGroup *paramGroup, double fx);

void WriteAlgMetrics(AlgorithmABC * pAlg);
void WriteMelt(int count, int max, char c);

// codes passed to WriteInnerEval() to identify the stage or algorithm
inline constexpr int WRITE_BRENT =   0;
inline constexpr int WRITE_GSECT =  -1;
inline constexpr int WRITE_SWTCH =  -2;
inline constexpr int WRITE_ENDED =  -3;
inline constexpr int WRITE_GA    =  -4;
inline constexpr int WRITE_PSO   =  -5;
inline constexpr int WRITE_SA    =  -6;
inline constexpr int WRITE_LEV   =  -7;
inline constexpr int WRITE_GRID  =  -8;
inline constexpr int WRITE_BIS   =  -9;
inline constexpr int WRITE_SMP   = -10;
inline constexpr int WRITE_DDS   = -11;
inline constexpr int WRITE_LHS   = -12;
inline constexpr int WRITE_USR   = -13;
inline constexpr int WRITE_JAC   = -14;
inline constexpr int WRITE_SCE   = -15;
inline constexpr int WRITE_GLUE  = -16;

void Write1dSearch(int count, int max);
void WriteInnerEval(int count, int max, char c);

void WriteGrid(GridStruct * pGrid, int size);
#endif /* WRITE_UTILITY_H */

