// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <gtest/gtest.h>

#include <BRepLib.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <gp_Ax2.hxx>

namespace
{
//! How many edges of theShape are smooth: coded above C0 between the faces beside them.
int nbSmooth(const TopoDS_Shape& theShape)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
  int aNb = 0;
  for (int anIndex = 1; anIndex <= anEdges.Extent(); ++anIndex)
  {
    if (BRep_Tool::MaxContinuity(TopoDS::Edge(anEdges(anIndex))) > GeomAbs_C0)
    {
      ++aNb;
    }
  }
  return aNb;
}
} // namespace

// The seam of a cylinder is smooth and its two rims are not, for every cylinder of many: the edges
// are looked at side by side and coded each its own.
TEST(BRepLib_EncodeRegularityTest, EverySeamOfManyCylindersIsSmoothAndNoRimIs)
{
  constexpr int   THE_NB = 200;
  BRep_Builder    aBuilder;
  TopoDS_Compound aMany;
  aBuilder.MakeCompound(aMany);
  for (int anIndex = 0; anIndex < THE_NB; ++anIndex)
  {
    const gp_Ax2 aPlace(gp_Pnt(10.0 * anIndex, 0.0, 0.0), gp::DZ());
    aBuilder.Add(aMany, BRepPrimAPI_MakeCylinder(aPlace, 1.0 + 0.01 * anIndex, 5.0).Shape());
  }
  BRepLib::EncodeRegularity(aMany);
  EXPECT_EQ(nbSmooth(aMany), THE_NB);
}

// A shell and the solid that holds it: every edge is met twice, and coded as once.
TEST(BRepLib_EncodeRegularityTest, AShellBesideItsSolidIsCodedAsTheSolidAlone)
{
  const TopoDS_Shape aSolid = BRepPrimAPI_MakeCylinder(3.0, 5.0).Shape();
  BRep_Builder       aBuilder;
  TopoDS_Compound    aBoth;
  aBuilder.MakeCompound(aBoth);
  aBuilder.Add(aBoth, TopExp_Explorer(aSolid, TopAbs_SHELL).Current());
  aBuilder.Add(aBoth, aSolid);
  BRepLib::EncodeRegularity(aBoth);
  EXPECT_EQ(nbSmooth(aSolid), 1);
}
