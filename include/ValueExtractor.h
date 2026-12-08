#ifndef VALUE_EXTRACTOR_H
#define VALUE_EXTRACTOR_H

#include "MyHeaderInc.h"

/******************************************************************************
class ValueExtractor
******************************************************************************/
class ValueExtractor
{
   public:
      ValueExtractor(IroncladString file, bool bQuitOnErr, double errVal);
      ValueExtractor(void);
      ~ValueExtractor(void){ DBG_PRINT("ValueExtractor::DTOR"); Destroy();}
      void Destroy(void);

      void   Insert(IroncladString name);
      void   ReadOutputFiles(void);
      bool ExtractValue(IroncladString name, IroncladString search, int line, 
                          int col, char tok, double * val);

      StringType GetFilename(void) { return m_FileName; };
      ValueExtractor* GetNext(void) { return m_pNxt; }

   private:
      void FileToString(void);
      bool ExtractValue(IroncladString search, int line, int col, char tok, double * val);
      ValueExtractor * GetByName(IroncladString name);
              
      IroncladString   GetName(void)     { return m_FileName;}
      void SetNext(ValueExtractor * pNxt){ delete m_pNxt; m_pNxt = pNxt;}

      StringType m_FileName;

      StringType m_DataStr;
      int m_DataSize;
      bool m_bQuitOnError;
      double m_ErrorVal;

      ValueExtractor * m_pNxt;
}; /* end class ValueExtractor */
  
#endif /* VALUE_EXTRACTOR_H */

