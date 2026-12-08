#ifndef TIED_RESP_VAR_H
#define TIED_RESP_VAR_H

#include "MyHeaderInc.h"

// parent class
#include "RespVarABC.h"

/******************************************************************************
class TiedRespVarLin1

Represents a linear function of one resp. var. (F = aX+b)
******************************************************************************/
class TiedRespVarLin1 : public RespVarABC
{
   public:      
      TiedRespVarLin1(void);
      TiedRespVarLin1(IroncladString name, RespVarABC * p1, 
                    UnmoveableString configStr);
      ~TiedRespVarLin1(void){ DBG_PRINT("TiedRespVarLin1::DTOR"); Destroy();}
      void Destroy(void);

      void   Write(FILE * pFile, int type);      
      double GetCurrentVal(void);     
      double GetInitialVal(void);
      void SetCurrentVal(double curVal){ return;} //do nothing...
      UnchangeableString GetName(void){ return m_pName;}
            
   private:
      StringType m_pName;
      RespVarABC * m_pTie;
      double m_C1, m_C0; //coefficients      
}; /* end class TiedRespVarLin1 */

/******************************************************************************
class TiedRespVarLin2

Represents a linear function of two resp. vars (F = aX + bY + cXY + d)
******************************************************************************/
class TiedRespVarLin2 : public RespVarABC
{
   public:      
      TiedRespVarLin2(void);
      TiedRespVarLin2(IroncladString name, RespVarABC * p1, RespVarABC * p2,
                    UnmoveableString configStr);
      ~TiedRespVarLin2(void){ DBG_PRINT("TiedRespVarLin2::DTOR"); Destroy();}
      void Destroy(void);

      void   Write(FILE * pFile, int type);
      double GetCurrentVal(void);     
      double GetInitialVal(void);
      void SetCurrentVal(double curVal){ return;} //do nothing...
      UnchangeableString GetName(void){ return m_pName;}

   private:
      StringType m_pName;
      RespVarABC * m_pTie1;
      RespVarABC * m_pTie2;
      double m_C3, m_C2, m_C1, m_C0; //coefficients
}; /* end class TiedRespVarLin2 */

/******************************************************************************
class TiedRespVarWsum

Represents a weighted sum of resp. vars (F = w1*X1 + w2*X2 + ... + wn*Xn)
******************************************************************************/
class TiedRespVarWsum : public RespVarABC
{
   public:      
      TiedRespVarWsum(void);
      TiedRespVarWsum(IroncladString name, RespVarABC ** pList, int nrv, 
                      UnmoveableString configStr);
      ~TiedRespVarWsum(void){ DBG_PRINT("TiedRespVarWsum::DTOR"); Destroy();}
      void Destroy(void);

      void   Write(FILE * pFile, int type);
      double GetCurrentVal(void);     
      double GetInitialVal(void);
      void SetCurrentVal(double curVal){ return;} //do nothing...
      UnchangeableString GetName(void){ return m_pName;}

   private:
      StringType m_pName;
      RespVarABC ** m_pList; //response variables
      double * m_pWgt; //weights
      int m_Num;
}; /* end class TiedRespVarWsum */

#endif /* TIED_RESP_VAR_H */
