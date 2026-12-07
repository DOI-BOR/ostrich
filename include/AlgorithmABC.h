#ifndef ALGORITHM_ABC_H
#define ALGORITHM_ABC_H

#include "MyHeaderInc.h"

#define MAX_COUNT (3) //max. # iterations to tolerate without dec. obj. func.

/******************************************************************************
class AlgorithmABC
   Algorithms utilize the Optimize() subroutine to perform optimization on a 
   given Objective Function, or use Calibrate() to perform Least-Squares
   regression on a given Model.
******************************************************************************/
class AlgorithmABC
{
   public:
	  virtual ~AlgorithmABC(void) { DBG_PRINT("AlgorithmABC::DTOR"); }
      virtual void Destroy(void)=0;
      virtual void Optimize(void)=0;
      virtual void Calibrate(void)=0;      
      virtual void WriteMetrics(FILE * pFile)=0;
      virtual void WarmStart(void)=0;
      virtual int  GetCurrentIteration(void)=0;
}; /* end class Algorithm */

#endif /* ALGORITHM_ABC_H */

