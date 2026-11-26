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

#include <TopAbs_State.hxx>
#include <TopExp_Explorer.hxx>
#include <TopOpeBRepBuild_HBuilder.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Shape.hxx>

//! WHETHER A BLEND BUILT MADE ANY FACE: a face of an edge or of a vertex of its contours, or a face
//! of theBody split or laid again by the build; a build done with none of these is not done.
//! Reported behaviour: every edge of a cube of 10 rounded R5.001, R5.1 or R6, or bevelled 5.001 or
//! 6, is called done by the walk with the cube as it was, 1000 mm^3 and 6 faces. theMaker is a
//! fillet or a chamfer, theBuilder its builder.
template <class Maker, class Builder>
bool BRepFilletAPI_MadeAFace(const Maker&        theMaker,
                             Builder&            theBuilder,
                             const TopoDS_Shape& theBody)
{
  for (int IC = 1; IC <= theMaker.NbContours(); ++IC)
  {
    for (int J = 1; J <= theMaker.NbEdges(IC); ++J)
    {
      const TopoDS_Edge& anEdge = theMaker.Edge(IC, J);
      if (!theBuilder.Generated(anEdge).IsEmpty())
      {
        return true;
      }
      for (TopExp_Explorer aVertex(anEdge, TopAbs_VERTEX); aVertex.More(); aVertex.Next())
      {
        if (!theBuilder.Generated(aVertex.Current()).IsEmpty())
        {
          return true;
        }
      }
    }
  }
  const occ::handle<TopOpeBRepBuild_HBuilder> aBuilt = theBuilder.Builder();
  for (TopExp_Explorer aFace(theBody, TopAbs_FACE); aFace.More(); aFace.Next())
  {
    if (aBuilt->IsSplit(aFace.Current(), TopAbs_OUT) || aBuilt->IsSplit(aFace.Current(), TopAbs_IN)
        || aBuilt->IsSplit(aFace.Current(), TopAbs_ON)
        || aBuilt->RebuiltFace(aFace.Current()) != nullptr)
    {
      return true;
    }
  }
  return false;
}

#endif
