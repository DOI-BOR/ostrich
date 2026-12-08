#ifndef OBSERVATION_GROUP_H
#define OBSERVATION_GROUP_H

#include "MyHeaderInc.h"

// forward decs
class Observation;
class ValueExtractor;

/******************************************************************************
class ObservationGroup

  contains a collection of observation points
  operations pertaining to the observation group as a whole are done here.
******************************************************************************/
class ObservationGroup
{
   public:
      ObservationGroup(void);
      //copy CTOR, used by surrogate models
      ObservationGroup(ObservationGroup * pCopy, UnmoveableString pFileName); 
      ObservationGroup(Observation** m_pObsList, ValueExtractor* m_pObsFiles, int m_NumObs, int m_NumGroups);
      ~ObservationGroup(void){ DBG_PRINT("ObservationGroup::DTOR"); Destroy(); }
      void Destroy(void);

      void WriteList(FILE * pFile, int type);
      void ExtractVals(void);
      int GetNumObs(void);
      int GetNumGroups(void);
      UnchangeableString GetGroup(int whichGroup);
      void ReadObservations(double * obs);
      void WriteObservations(Ironclad1DArray obs);
      void Write(FILE * pFile, int type, double * F);
      Observation * GetObsPtr(IroncladString name);
      Observation * GetObsPtr(int i);
      void ExcludeObs(UnchangeableString obs);

   private:
      void InitFromFile(IroncladString obsFileName);        

      Observation ** m_pObsList;

      //a linked list of ValueExtractor classes, one for each observation file
      ValueExtractor * m_pObsFiles;

      int m_NumObs;
      int m_NumGroups;
}; /* end class ObservationGroup */

#endif /* OBSERVATION_GROUP_H */



