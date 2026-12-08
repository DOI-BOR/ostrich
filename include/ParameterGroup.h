#ifndef PARAMETER_GROUP_H
#define PARAMETER_GROUP_H

#include "MyHeaderInc.h"
#include <vector>
#include <string>


//forward decs
class DatabaseABC;
class ParameterABC;
class TiedParamABC;
class GeomParamABC;
class FilePair;
class FilePipe;
struct AugVertexList;
struct AugCircle;

/******************************************************************************
class ParameterGroup

 Represents the collection of ingeter, continuou and combinatorial parameters 
 and deals with the group of parameters as a whole unit.
******************************************************************************/
class ParameterGroup
{
   public:
     ParameterGroup(bool initialize);
     ~ParameterGroup(void){ DBG_PRINT("ParameterGroup::DTOR"); Destroy();}
      void Destroy(void);

     void SubIntoFile(FilePipe * pPipe);
	 void SubIntoDbase(DatabaseABC * pDbase);
     void WriteDatabaseParameter(DatabaseABC * pDbase, char * find, char * replace);
     void Write(FILE * pFile, int type);     
     ParameterABC *GetParamPtr(int i);
     ParameterABC *GetParamPtr(IroncladString name);
     TiedParamABC *GetTiedParamPtr(IroncladString name);
     TiedParamABC *GetTiedParamPtr(int i);
     GeomParamABC* GetGeomParamPtr(IroncladString name);
     GeomParamABC* GetGeomParamPtr(int i);
     int GetNumParams(void);
     int GetNumTiedParams(void){ return m_NumTied;}
     void ReadParams(double * p);
     double WriteParams(Ironclad1DArray p);
     bool FixGeometry(void);
     void CheckBounds(void);
     void ExcludeParam(UnchangeableString prm);
     void WriteSuperMuseArgs(FILE * pFile);
     bool ExtractInitialValue(char * name, bool bFixFmt, double * pVal);
     MetaParameter GetMetaParam(IroncladString name);
     bool CheckExtraction(void){ return m_bExtracted;}

     int GetNumRealParams(void) { return m_NumRealParams; };
     int GetNumIntParams(void) { return m_NumIntParams; };

     int m_NumParams;
     int m_NumRealParams;
     int m_NumIntParams;
     char** m_ParamNameList; //list of parameter names
     int m_NumTied;
     int m_NumGeom;
     int m_NumExcl;

     ParameterABC** m_pList;
     ParameterABC** m_pExcl;
     TiedParamABC** m_pTied;
     GeomParamABC** m_pGeom;


   private:      


      void InitFromFile(IroncladString pParamFileName);
      int  CountParams(IroncladString pFileName);
      void GetParameterNames(IroncladString pFileName);
      int  GetNextEmptyParamIdx(void);
      void InitRealParams(IroncladString pFileName);
      void InitIntParams(IroncladString pFileName);
      void InitComboParams(IroncladString pFileName);
      void InitTiedParams(IroncladString pFileName);
      void InitGeomParams(IroncladString pFileName);
      bool m_bExtracted;
	  AugVertexList * InitAugVertex(IroncladString xstr, IroncladString ystr,
                                    IroncladString zstr);
	  AugCircle * InitAugCircle(IroncladString xstr, IroncladString ystr,
                                    IroncladString zstr, IroncladString rstr);
}; /* end class ParameterGroup */

#endif /* PARAMETER_GROUP_H */

