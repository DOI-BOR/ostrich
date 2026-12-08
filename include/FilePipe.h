#ifndef FILE_PIPE_H
#define FILE_PIPE_H

#include "MyHeaderInc.h"

/******************************************************************************
class FilePipe
   The class mainly deals with the I/O opearations of a file.
   
   Hence each object of this class is associated with a file and
   the whole file is first read and stored into a STRING.

   Operations are done on the STRING and the STRING is then 
   written into a file when the object of this class is destroyed.
********************************************************************************/
class FilePipe
{ 
   private:
      StringType m_pInFile;
      StringType m_pOutFile;

      /* template file string */
      StringType m_pDataStr;
      int m_DataSize;

      /* replacement file string */
      StringType m_pRepStr;
      int m_RepSize;

   public :
      FilePipe(IroncladString in, IroncladString out);
	  ~FilePipe(void){ DBG_PRINT("FilePipe::DTOR"); Destroy(); }
      void Destroy(void);

      int FindAndReplace(IroncladString find, IroncladString replace);
      void FileToString(void);
      void StringToFile(void);
      StringType GetTemplateFileName(void){ return m_pInFile;}
      StringType GetModelInputFileName(void){ return m_pOutFile;}
}; /* end class FilePipe */

#endif /* FILE_PIPE_H */




