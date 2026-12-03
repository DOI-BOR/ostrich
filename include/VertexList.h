/******************************************************************************
File      : VertexList.h
Author    : L. Shawn Matott
Copyright : 2004, L. Shawn Matott

Encapsulates a list of vertices which make up a geometric shape. Two kinds of
vertex lists are defined, one contains constant values for all vertices, while
the other (augmented) list can contain parameters in place of actual values.

Version History
11-29-04    lsm   Created
******************************************************************************/
#ifndef VERTEX_LIST_H
#define VERTEX_LIST_H

#include "MyHeaderInc.h"

//forward decs
class ParameterABC;
class TiedParamABC;

/* define a structure to contain geometry vertices */
struct VertexList {
   double x, y, z;
   VertexList * pNxt;   // next vertex in the list
};

/* define a structure to contain augmented geometry vertices */
struct AugVertexList {
   ParameterABC * px, * py, * pz;   // parameters that set the coordinates
   TiedParamABC * tx, * ty, * tz;   // tied parameters that set the coordinates
   double x, y, z;                  // fixed coordinate values
   AugVertexList * pNxt;            // next vertex in the list
};

/* define a structure to contain augmented circle vertices */
struct AugCircle {
   ParameterABC * px, * py, * pz, * pr;   // parameters that set center and radius
   TiedParamABC * tx, * ty, * tz, * tr;   // tied parameters that set center and radius
   double x, y, z, r;                     // fixed center and radius values
};

void ConvertAugCircle(AugCircle * pAug, Circle2D * pCirc, double * pZ);
void ConvertAugVertex(AugVertexList * pVert, VertexList * pConv);
void DestroyVertexList(VertexList * pList);
void DestroyAugVertexList(AugVertexList * pList);

#endif /* VERTEX_LIST_H */
