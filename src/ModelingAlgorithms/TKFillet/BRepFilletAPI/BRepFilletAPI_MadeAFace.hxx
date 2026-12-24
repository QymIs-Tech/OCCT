// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BRepFilletAPI_MadeAFace_HeaderFile
#define _BRepFilletAPI_MadeAFace_HeaderFile

#include <BRep_Tool.hxx>
#include <ChFiDS_Spine.hxx>
#include <NCollection_Map.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>

//! WHETHER A BLEND BUILT MADE ANY FACE: a face of the result on a surface no face of theBody lies
//! on. A rounding or a bevel lays its faces on surfaces of its own; a face split or laid again
//! keeps the surface it had. A build done with none is not done. Reported behaviour: every edge of
//! a cube of 10 rounded R5.001, R5.1 or R6, or bevelled 5.001 or 6, is called done by the walk with
//! the cube as it was, 1000 mm^3 and 6 faces - the faces of its edges named and left out, the faces
//! of the cube split into themselves. theBuilder is the builder of a fillet or a chamfer.
template <class Builder>
bool BRepFilletAPI_MadeAFace(Builder& theBuilder, const TopoDS_Shape& theBody)
{
  // the surface each face holds, not a copy moved by its location
  const auto held = [](const TopoDS_Shape& theFace) {
    TopLoc_Location aWhere;
    return occ::handle<Standard_Transient>(BRep_Tool::Surface(TopoDS::Face(theFace), aWhere));
  };
  NCollection_Map<occ::handle<Standard_Transient>> aSurfaces;
  for (TopExp_Explorer aFace(theBody, TopAbs_FACE); aFace.More(); aFace.Next())
  {
    aSurfaces.Add(held(aFace.Current()));
  }
  for (TopExp_Explorer aFace(theBuilder.Shape(), TopAbs_FACE); aFace.More(); aFace.Next())
  {
    if (!aSurfaces.Contains(held(aFace.Current())))
    {
      return true;
    }
  }
  return false;
}

//! WHETHER A BLEND BUILT TOOK EVERY CONTOUR IT WAS ASKED: a contour every edge of which still
//! stands in the result was not blended. The upright edges of a prism of six sides, 2.5 from its
//! axis to each, rounded R2.5001 are called done by the walk with the prism as it was, 108.25 mm^3,
//! and the cylinder in it, 98.17 mm^3, beside it in one shape.
template <class Builder>
bool BRepFilletAPI_TookEveryContour(Builder& theBuilder)
{
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aStanding;
  for (TopExp_Explorer anEdge(theBuilder.Shape(), TopAbs_EDGE); anEdge.More(); anEdge.Next())
  {
    aStanding.Add(anEdge.Current());
  }
  for (int anIC = 1; anIC <= theBuilder.NbElements(); ++anIC)
  {
    const occ::handle<ChFiDS_Spine> aSpine  = theBuilder.Value(anIC);
    bool                            isTaken = false;
    for (int anEdge = 1; anEdge <= aSpine->NbEdges() && !isTaken; ++anEdge)
    {
      isTaken = !aStanding.Contains(aSpine->Edges(anEdge));
    }
    if (!isTaken)
    {
      return false;
    }
  }
  return true;
}

#endif
