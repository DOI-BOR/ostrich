#ifndef QUAD_TREE_H
#define QUAD_TREE_H

#include "MyHeaderInc.h"

//Quad tree node definition
typedef struct QUAD_NODE_STRUCT
{
   int lvl;
   double upr;
   double lwr;
   double mid;
   struct QUAD_NODE_STRUCT * pLeft;
   struct QUAD_NODE_STRUCT * pRight;
}QuadNodeStruct;

/******************************************************************************
class QuadTree

Encapsulates a Quad tree.
******************************************************************************/
class QuadTree
{
   private:
      QuadNodeStruct * m_pTree;
      int m_NumLvls;

   public:      
      QuadTree(void);
      QuadTree(double lwr, double upr);
      ~QuadTree(void){ DBG_PRINT("QuadTree::DTOR"); Destroy(); }
      void Destroy(void);

      void Init(double lwr, double upr);
      void Expand(void);
      double * GetLevel(int lvl);      
}; /* end class QuadTree */

double * GetTreeCombo(int lvl, int idx, QuadTree * pList, int size);

#endif /* QUAD_TREE_H */

