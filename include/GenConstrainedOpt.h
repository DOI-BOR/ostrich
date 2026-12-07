#ifndef GCOP_H
#define GCOP_H

#include "MyHeaderInc.h"

// parent class
#include "ObjectiveFunction.h"

//forward declarations
class ConstraintABC;
class RespVarABC;
class ResponseVarGroup;
class ParameterGroup;

/******************************************************************************
class GCOP (General Constrained Optimization Problem)
******************************************************************************/
class GCOP : public ObjectiveFunction
{
   public :
      ~GCOP(void){ DBG_PRINT("GCOP::DTOR"); Destroy(); }
      void Destroy(void);
      GCOP(ParameterGroup * pParamGroup);      
      int CalcMultiObjFunc(double * pF, int nObj);
      double CalcObjFunc(void);
      void WriteSetupToFile(FILE * pFile);
      void WriteConstraints(FILE * pFile, int type);
      ConstraintABC * GetConstraintPtr(IroncladString pName);
	  void * GetResponseVarGroup(void);

   private :
      void InitFromFile(void);
      void InitResponseVars(void);
      void InitConstraints(void);

      LmtPenType  m_PenType;

      RespVarABC * m_pCostFunc;

      //multi-objective formulation
      RespVarABC ** m_pMultiObjCostFunc;
      int m_NumMultiObjCostFuncs;

      ParameterGroup * m_pParamGroup; // design variables
      ResponseVarGroup * m_pRespGroup; // response variables
      ConstraintABC * m_pConstraints; //linked-list of constraints
}; /* end class GCOP */

//free functions
IroncladString GetPenMethStr(LmtPenType i);

#endif /* GCOP */
