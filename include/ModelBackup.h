#ifndef MODEL_BACKUP_H
#define MODEL_BACKUP_H

#include "MyHeaderInc.h"

// forward decs
class ModelABC;
class ResponseVarGroup;

/******************************************************************************
class ModelBackup
******************************************************************************/
class ModelBackup
{
   public :
      ModelBackup(ModelABC * pModel);
      ~ModelBackup(void){ DBG_PRINT("ModelBackup::DTOR"); Destroy(); }
      void Destroy(void);

      void Store(void);
      void SemiRestore(void);
      void FullRestore(void);
      void SetResponseVarGroup(ResponseVarGroup * pRV);

      double GetParam(int i){ return m_pParams[i];} //parameters
      double GetObs(int i, bool bTransformed, bool bWeighted); //observations
      double GetPred(int i){ return m_pPred[i];} //predictions

   private:
      void StoreParamVals(void);
      void StoreObsVals(void);
      void RestoreParamVals(void);
      void RestoreObsVals(void);
      void StorePredictedVals(void);
      void RestorePredictedVals(void);

      ModelABC * m_pModel;
      double * m_pParams;
      int m_NumParams;
      double * m_pObs;
      int m_NumObs;
      ResponseVarGroup * m_pRV;
      double * m_pPred;
      int m_NumPred;
      double m_ObjFuncVal;
}; /* end class ModelBackup */

#endif /* MODEL_BACKUP_H */


