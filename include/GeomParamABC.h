#ifndef GEOM_PARAM_ABC_H
#define GEOM_PARAM_ABC_H

#include "MyHeaderInc.h"

//forward decs
struct AugVertexList;
struct VertexList;
struct AugCircle;

#define MY_POLYGON_TYPE (0)
#define MY_LINE_TYPE (1)
#define MY_CIRCLE_TYPE (2)

/******************************************************************************
class GeomParamABC

Abstract base class of a geometry-parameter.
******************************************************************************/
class GeomParamABC
{
   public:
      virtual ~GeomParamABC(void){ DBG_PRINT("GeomParamABC::DTOR"); }
      virtual void Destroy(void) = 0;
      virtual void   Convert(void) = 0;
      virtual bool   Reorder(void) = 0;
      virtual bool   FixVertices(GeomParamABC * pOther) = 0;
      virtual int    GetValStrSize(void) = 0;
      virtual void   GetValAsStr(UnmoveableString valStr) = 0;
      virtual void   Write(FILE * pFile, int type) = 0;
      virtual UnchangeableString GetName(void) = 0;      
	  virtual void InsertVertex(AugVertexList * pNew) = 0;
	  virtual VertexList * FixVertex(Segment2D * pSeg) = 0;
	  virtual VertexList * GetVertexList(int * type) = 0;
}; /* end class GeomParamABC */

/******************************************************************************
class GeomParamLine3

Represents a line geometry having 2 spatial coordinates (x,y) and one 
non-spatial value (z) at each vertex.
******************************************************************************/
class GeomParamLine3 : public GeomParamABC
{
   public:      
      GeomParamLine3(void);
      GeomParamLine3(IroncladString name);
      ~GeomParamLine3(void){ DBG_PRINT("GeomParamLine3::DTOR"); Destroy(); }
      void Destroy(void);

      void   Convert(void);
      bool   Reorder(void);
      bool   FixVertices(GeomParamABC * pOther);
      int    GetValStrSize(void);
      void   GetValAsStr(UnmoveableString valStr);
      void   Write(FILE * pFile, int type);      
      UnchangeableString GetName(void){ return m_pName;}
	  void InsertVertex(AugVertexList * pNew);
      VertexList * GetVertexList(int * type){ *type = MY_LINE_TYPE; return m_pFixed;}

   private:
      VertexList * FixVertex(Segment2D * pSeg);

      StringType m_pName;
      AugVertexList * m_pInit;
      VertexList * m_pFixed;
}; /* end class GeomParamLine3 */

/******************************************************************************
class GeomParamPoly3

Represents a polygon geometry having 2 spatial coordinates (x,y) and one 
non-spatial value (z) at each vertex.
******************************************************************************/
class GeomParamPoly3 : public GeomParamABC
{
   public:      
      GeomParamPoly3(void);
      GeomParamPoly3(IroncladString name);
      ~GeomParamPoly3(void){ DBG_PRINT("GeomParamPoly3::DTOR"); Destroy(); }
      void Destroy(void);

      void   Convert(void);
      bool   Reorder(void);
      bool   FixVertices(GeomParamABC * pOther);
      int    GetValStrSize(void);
      void   GetValAsStr(UnmoveableString valStr);
      void   Write(FILE * pFile, int type);
      UnchangeableString GetName(void){ return m_pName;}
	  void InsertVertex(AugVertexList * pNew);
      VertexList * GetVertexList(int * type){ *type = MY_POLYGON_TYPE; return m_pFixed;}

   private:
      VertexList * FixVertex(Segment2D * pSeg);

      StringType m_pName;
      AugVertexList * m_pInit;
      VertexList * m_pFixed;
}; /* end class GeomParamPoly3 */

/******************************************************************************
class GeomParamPoly2

Represents a polygon geometry having 2 spatial coordinates (x,y) at each vertex.
******************************************************************************/
class GeomParamPoly2 : public GeomParamABC
{
   public:      
      GeomParamPoly2(void);
      GeomParamPoly2(IroncladString name);
      ~GeomParamPoly2(void){ DBG_PRINT("GeomParamPoly2::DTOR"); Destroy(); }
      void Destroy(void);

      void   Convert(void);
      bool   Reorder(void);
      bool   FixVertices(GeomParamABC * pOther);      
      int    GetValStrSize(void);
      void   GetValAsStr(UnmoveableString valStr);
      void   Write(FILE * pFile, int type);
      UnchangeableString GetName(void){ return m_pName;}
	  void InsertVertex(AugVertexList * pNew);
      VertexList * GetVertexList(int * type){ *type = MY_POLYGON_TYPE; return m_pFixed;}

   private:
      VertexList * FixVertex(Segment2D * pSeg);
      StringType m_pName;
      AugVertexList * m_pInit;
      VertexList * m_pFixed;
}; /* end class GeomParamPoly2 */

/******************************************************************************
class GeomParamCirc4

Represents a circle geometry having center at (x,y) radius of r and one 
non-spatial value (z).
******************************************************************************/
class GeomParamCirc4 : public GeomParamABC
{
   public:      
      GeomParamCirc4(void);
      GeomParamCirc4(IroncladString name, AugCircle  * pData);
      ~GeomParamCirc4(void){ DBG_PRINT("GeomParamCirc4::DTOR"); Destroy(); }
      void Destroy(void);

      void   Convert(void);
      bool   Reorder(void){ return true;}
      bool   FixVertices(GeomParamABC * pOther);      
      int    GetValStrSize(void){ return 100;}
      void   GetValAsStr(UnmoveableString valStr);
      void   Write(FILE * pFile, int type);
      UnchangeableString GetName(void){ return m_pName;}
	  void InsertVertex(AugVertexList * pNew){ return; }
      VertexList * GetVertexList(int * type);

   private:
      VertexList * FixVertex(Segment2D * pSeg);
      StringType m_pName;
      AugCircle   * m_pInit;
      Circle2D   m_Fixed;
      double     m_Zcur;
}; /* end class GeomParamCirc4 */

#endif /* GEOM_PARAM_ABC_H */
