#include <string.h>
#include "FilePair.h"
#include "FilePipe.h"
#include "Exception.h"

/******************************************************************************
CTOR

Creates a file pair.
******************************************************************************/
FilePair::FilePair(IroncladString in, IroncladString out)
{
   int len;

   len = (int)strlen(in) + 1;
   NEW_PRINT("char", len);
   m_pInFile = new char[len];

   len = (int)strlen(out) + 1;
   NEW_PRINT("char", len);
   m_pOutFile = new char[len];   
   MEM_CHECK(m_pOutFile);

   m_pNxt = NULL;

   //create file pipe and read template file into memory
   NEW_PRINT("FilePipe", 1);
   m_pPipe = new FilePipe(in, out);   
   MEM_CHECK(m_pPipe);
   m_pPipe->FileToString();

   strcpy(m_pInFile, in);
   strcpy(m_pOutFile, out);

   IncCtorCount();
} /* end CTOR */

/******************************************************************************
Destroy()

Frees up the file pair list.
******************************************************************************/
void FilePair::Destroy(void)
{   
   delete [] m_pInFile;
   delete [] m_pOutFile;
   delete m_pPipe;
   delete m_pNxt;
   IncDtorCount();
}/* end Destroy() */

/******************************************************************************
InsertPair()

Insert a FilePair into the file pair list.
******************************************************************************/
void FilePair::InsertPair(FilePair * pNxt)
{
   FilePair * pCur;

   pCur = this;

   while(pCur->GetNext() != NULL){ pCur = pCur->GetNext();}

   pCur->SetNext(pNxt);
}/* end InsertPair() */

/******************************************************************************
SetNext()

Sets the pointer to the next FilePair in the file pair list.
******************************************************************************/
void FilePair::SetNext(FilePair * pNxt)
{
   delete m_pNxt;
   m_pNxt = pNxt;
}/* end SetNext() */
