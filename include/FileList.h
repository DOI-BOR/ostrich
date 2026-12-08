#ifndef FILE_LIST_H
#define FILE_LIST_H

#include "MyHeaderInc.h"
#include <filesystem>
#include <string>
#include <vector>

/******************************************************************************
class FileList

A container class for the names of files. Implemented as a linked list.
******************************************************************************/
class FileList
{
   public:
       FileList(IroncladString name);
      ~FileList(void){ DBG_PRINT("FileList::DTOR"); Destroy(); }
      void Destroy(void);
      void Insert(IroncladString name);
      void Cleanup(std::filesystem::path dir);
      FileList * GetNext(void){ return m_pNxt;}
      IroncladString GetName(void){ return m_Name;}

   private:
      char m_Name[DEF_STR_SZ];
      FileList * m_pNxt;
}; /* end class FileList */

#endif /* FILE_LIST_H */
