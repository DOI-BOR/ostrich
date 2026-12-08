#ifndef SUPER_MUSE_H
#define SUPER_MUSE_H

#include "MyHeaderInc.h"

// forward decs
class ModelABC;
class ParameterGroup;

typedef struct ENV_VAR_LIST
{
  char pVar[1000];
  char pVal[1000];
  struct ENV_VAR_LIST * pNxt;
}EnvVarList;

/******************************************************************************
class SuperMUSE

Interfaces Ostrich with the SuperMUSE Tasker/Client job-management and job-
scheduling utilities.
******************************************************************************/
class SuperMUSE
{   
   public:
      SuperMUSE(FILE * pFile, ModelABC * pModel);
     ~SuperMUSE(void){ DBG_PRINT("SuperMUSE::DTOR"); Destroy(); }
      void Destroy(void);
      void WriteTask(ParameterGroup * pGroup);
      void FinishTaskFile(void);
      bool WaitForTasker(void);
      double GatherResult(int taskid);
      void WriteSetup(FILE * pFile);     
      void EnvVarCleanup(void);

   private:
      //mapping of environment variables
      void LoadEnvVars(char * pEnvVarFile);
      void UnloadEnvVars(void);
      void ReplaceEnvVars(char * pTarget);      
      EnvVarList * m_pEnvVars;

      char m_Server[1000];
      char m_TaskFile[1000];
      char m_TempFile[1000];
      char m_SuccessFile[1000];
      char m_ErrorFile[1000];
      char m_ScriptFile[1000];
      char m_ArgsFile[1000];
      char m_ClientDir[1000];
      char m_ServerDir[1000];
      int m_MaxJobTime; 
      int m_TaskID;  
      ModelABC * m_pModel;
}; /* end class SuperMUSE */

#endif /* SUPER_MUSE_H */


