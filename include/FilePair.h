#ifndef FILE_PAIR_H
#define FILE_PAIR_H

#include "MyHeaderInc.h"

//forward declararation
class FilePipe;

/******************************************************************************
class FilePair

A container class for the names of two files. Implemented as a linked list.
******************************************************************************/
class FilePair
{
   public:
       FilePair(IroncladString in, IroncladString out);
      ~FilePair(void){ DBG_PRINT("FilePair::DTOR"); Destroy(); }
      void Destroy(void);
      void InsertPair(FilePair * pNxt);
      FilePair * GetNext(void) { return m_pNxt;}
      FilePipe * GetPipe(void) { return m_pPipe;}

   private:
      void SetNext(FilePair * pNxt);

      StringType m_pInFile;
      StringType m_pOutFile;
      FilePipe * m_pPipe;
      FilePair * m_pNxt;      
}; /* end class FilePair */

#endif /* FILE_PAIR_H */



