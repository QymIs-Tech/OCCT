// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

// The fillets and chamfers the builder lays on demand: edges asked only, corners standing back, a
// section family other than the circle on stripes of faces and of edges, the corner of a bevel
// beside an edge with no blend of its own.

#include <BRepPrimAPI_MakeCylinder.hxx>
#include <gp_Pln.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <Law_Composite.hxx>
#include <ChFiDS_ElSpine.hxx>
#include <ChFiDS_FilSpine.hxx>
#include <ChFi3d_FilBuilder.hxx>
#include <BRepPrimAPI_MakeHalfSpace.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <BlendFunc_SectionFamily.hxx>
#include <BRep_Builder.hxx>
#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepTools_ReShape.hxx>
#include <Geom_Circle.hxx>
#include <BRepAlgoAPI_Splitter.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <BRepTools.hxx>
#include <ChFi3d.hxx>
#include <Geom2d_Curve.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Trsf.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <Standard_DomainError.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Compound.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Iterator.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopTools_ShapeMapHasher.hxx>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include <gtest/gtest.h>

namespace
{
//! A sample not distributed read from the folder QYM_BLEND_SAMPLES names: the shape, or why it is
//! not at hand (the test is then passed over).
struct Sample
{
  TopoDS_Shape Shape;
  std::string  Missing;
};

//! The sample theName read from the folder QYM_BLEND_SAMPLES names.
Sample ReadSample(const char* theName)
{
  const char* aFolder = std::getenv("QYM_BLEND_SAMPLES");
  if (aFolder == nullptr)
  {
    return Sample{TopoDS_Shape(), "PASSED OVER: QYM_BLEND_SAMPLES names no folder of samples"};
  }
  Sample       aSample;
  BRep_Builder aBuilder;
  if (!BRepTools::Read(aSample.Shape, (std::string(aFolder) + "/" + theName).c_str(), aBuilder))
  {
    aSample.Missing = std::string("PASSED OVER: no ") + theName + " among the samples";
  }
  return aSample;
}

//! The volume of a shape.
double Volume(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps);
  return aProps.Mass();
}

//! The edges of `theShape` with an end within `theTol` of `theAt`.
std::vector<TopoDS_Edge> EdgesAt(const TopoDS_Shape& theShape, const gp_Pnt& theAt, const double theTol = 1.e-6)
{
  std::vector<TopoDS_Edge> anEdges;
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aMap;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, aMap);
  for (int i = 1; i <= aMap.Extent(); i++)
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(aMap.FindKey(i));
    TopoDS_Vertex      aFirst, aLast;
    TopExp::Vertices(anEdge, aFirst, aLast);
    if (aFirst.IsNull() || aLast.IsNull())
    {
      continue;
    }
    if (BRep_Tool::Pnt(aFirst).Distance(theAt) < theTol || BRep_Tool::Pnt(aLast).Distance(theAt) < theTol)
    {
      anEdges.push_back(anEdge);
    }
  }
  return anEdges;
}

//! The edge of `theShape` whose middle lies within `theTol` of `theAt`.
TopoDS_Edge EdgeThrough(const TopoDS_Shape& theShape, const gp_Pnt& theAt, const double theTol = 1.e-6)
{
  for (TopExp_Explorer anExp(theShape, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    double             aFirst, aLast;
    const auto         aCurve = BRep_Tool::Curve(anEdge, aFirst, aLast);
    if (!aCurve.IsNull() && aCurve->Value(0.5 * (aFirst + aLast)).Distance(theAt) < theTol)
    {
      return anEdge;
    }
  }
  return TopoDS_Edge();
}

//! The largest angle, in degrees, between the normals of the two faces of `theEdge` at points along
//! it, read on each face's own curve of the edge.
double LargestKink(const TopoDS_Edge& theEdge, const TopoDS_Face& theFirst, const TopoDS_Face& theSecond)
{
  double aKink = 0.0;
  double aFirst, aLast;
  BRep_Tool::Range(theEdge, aFirst, aLast);
  for (int k = 1; k < 20; k++)
  {
    const double t = aFirst + (aLast - aFirst) * k / 20.0;
    gp_Dir       aNormals[2];
    bool         aRead = true;
    int          j     = 0;
    for (const TopoDS_Face& aFace : {theFirst, theSecond})
    {
      double     aF, aL;
      const auto aPCurve = BRep_Tool::CurveOnSurface(theEdge, aFace, aF, aL);
      if (aPCurve.IsNull())
      {
        aRead = false;
        break;
      }
      const gp_Pnt2d       aUV = aPCurve->Value(t);
      BRepAdaptor_Surface  aSurface(aFace);
      BRepLProp_SLProps    aProps(aSurface, aUV.X(), aUV.Y(), 1, 1.e-7);
      if (!aProps.IsNormalDefined())
      {
        aRead = false;
        break;
      }
      aNormals[j] = aProps.Normal();
      if (aFace.Orientation() == TopAbs_REVERSED)
      {
        aNormals[j].Reverse();
      }
      j++;
    }
    if (aRead)
    {
      aKink = std::max(aKink, aNormals[0].Angle(aNormals[1]) * 180.0 / M_PI);
    }
  }
  return aKink;
}

//! How many edges of `theShape` join two faces at an angle: their normals more than 1.5 deg apart
//! somewhere along the edge.
int SharpEdges(const TopoDS_Shape& theShape)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aMap;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_EDGE, TopAbs_FACE, aMap);
  int aSharp = 0;
  for (int i = 1; i <= aMap.Extent(); i++)
  {
    const NCollection_List<TopoDS_Shape>& aFaces = aMap(i);
    if (aFaces.Extent() != 2 || aFaces.First().IsSame(aFaces.Last()))
    {
      continue;
    }
    if (LargestKink(TopoDS::Edge(aMap.FindKey(i)), TopoDS::Face(aFaces.First()), TopoDS::Face(aFaces.Last())) > 1.5)
    {
      aSharp++;
    }
  }
  return aSharp;
}

//! A box of 20 with its upright edge at (20, 20) rounded R5: its top edges at that corner go on
//! tangent into the arc of the rounding.
TopoDS_Shape RoundedBox()
{
  const TopoDS_Shape       aBox = BRepPrimAPI_MakeBox(20.0, 20.0, 20.0).Shape();
  BRepFilletAPI_MakeFillet aRound(aBox);
  aRound.Add(5.0, EdgeThrough(aBox, gp_Pnt(20.0, 20.0, 10.0)));
  return aRound.Shape();
}
} // namespace

// The edges asked only: a top edge going on tangent into a rounded corner rounds alone where the
// tangent propagation is off, and takes its tangent chain where it is on.
TEST(ChFi3d_BuilderTest, TangentPropagationOffRoundsTheEdgesAskedOnly)
{
  const TopoDS_Shape aRounded = RoundedBox();
  const TopoDS_Edge  aTop     = EdgeThrough(aRounded, gp_Pnt(7.5, 20.0, 20.0));
  ASSERT_FALSE(aTop.IsNull());
  BRepFilletAPI_MakeFillet anOn(aRounded);
  anOn.Add(1.0, aTop);
  BRepFilletAPI_MakeFillet anOff(aRounded);
  anOff.SetTangentPropagation(false);
  anOff.Add(1.0, aTop);
  EXPECT_EQ(anOn.NbEdges(1), 3);
  EXPECT_EQ(anOff.NbEdges(1), 1);
  anOff.Build();
  ASSERT_TRUE(anOff.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(anOff.Shape()).IsValid());
}

// A corner of three fillets standing back from its vertex builds and differs from the ball; past
// the edges beside the corner it is refused.
TEST(ChFi3d_BuilderTest, CornerOfFilletsStandsBackAsAskedAndNotPastItsEdges)
{
  const TopoDS_Shape             aBox    = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  const std::vector<TopoDS_Edge> aCorner = EdgesAt(aBox, gp_Pnt(10.0, 10.0, 10.0));
  ASSERT_EQ(aCorner.size(), 3u);
  const auto aRounded = [&](const double theSetback) {
    BRepFilletAPI_MakeFillet aFillet(aBox);
    aFillet.SetCornerSetback(theSetback);
    for (const TopoDS_Edge& anEdge : aCorner)
    {
      aFillet.Add(1.0, anEdge);
    }
    aFillet.Build();
    return aFillet.IsDone() && BRepCheck_Analyzer(aFillet.Shape()).IsValid() ? Volume(aFillet.Shape()) : -1.0;
  };
  const double aBall = aRounded(0.0);
  const double aBack = aRounded(2.0);
  ASSERT_GT(aBall, 0.0);
  ASSERT_GT(aBack, 0.0);
  EXPECT_GT(std::abs(aBack - aBall), 1.e-6);
  EXPECT_LT(aRounded(11.0), 0.0);
}

// A conic of the shoulder of the arc across a right angle is the arc; a curvature-continuous section
// takes off within a hundredth of what the arc takes off; a shoulder or a leg out of range is
// refused where the section is set.
TEST(ChFi3d_BuilderTest, SectionFamiliesOnAStraightEdgeAndTheirRange)
{
  const TopoDS_Shape aBox  = BRepPrimAPI_MakeBox(30.0, 10.0, 10.0).Shape();
  const TopoDS_Edge  anEdge = EdgeThrough(aBox, gp_Pnt(15.0, 0.0, 10.0));
  ASSERT_FALSE(anEdge.IsNull());
  const auto aTaken = [&](const BlendFunc_SectionFamily& theFamily) {
    BRepFilletAPI_MakeFillet aFillet(aBox);
    aFillet.Add(2.0, anEdge);
    aFillet.SetSection(theFamily, 1);
    aFillet.Build();
    return aFillet.IsDone() && BRepCheck_Analyzer(aFillet.Shape()).IsValid() ? Volume(aBox) - Volume(aFillet.Shape())
                                                                            : -1.0;
  };
  BlendFunc_SectionFamily aCircle;
  BlendFunc_SectionFamily aConic;
  aConic.Kind = BlendFunc_ConicSection;
  aConic.Rho  = std::sqrt(2.0) - 1.0;
  BlendFunc_SectionFamily aSmooth;
  aSmooth.Kind = BlendFunc_CurvatureContinuousSection;
  const double anArc = aTaken(aCircle);
  ASSERT_GT(anArc, 0.0);
  EXPECT_NEAR(aTaken(aConic), anArc, 1.e-6);
  EXPECT_NEAR(aTaken(aSmooth), anArc, 1.e-2 * anArc);
  BlendFunc_SectionFamily aShoulderOut = aConic;
  aShoulderOut.Rho                     = 1.0;
  BlendFunc_SectionFamily aLegOut      = aSmooth;
  aLegOut.Leg                          = 0.5;
  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.Add(2.0, anEdge);
  EXPECT_THROW(aFillet.SetSection(aShoulderOut, 1), Standard_DomainError);
  EXPECT_THROW(aFillet.SetSection(aLegOut, 1), Standard_DomainError);
}

// A ball R10 standing on a plate, its foot rounded R2, the rounding running onto the plate's edge:
// every family meets itself tangent where its stripe leaves the plate's top for the edge - as many
// sharp edges as the arc's body (laid to the edge itself a conic folded there 2.0 to 9.9 deg).
TEST(ChFi3d_BuilderTest, SectionFamilyRunsOntoAnEdgeWithoutAFold)
{
  const TopoDS_Shape aPlate = BRepPrimAPI_MakeBox(gp_Pnt(-20.0, -20.0, -15.0), gp_Pnt(20.0, 20.0, 0.0)).Shape();
  const TopoDS_Shape aBall  = BRepPrimAPI_MakeSphere(gp_Pnt(9.0, 0.0, 0.0), 10.0).Shape();
  const TopoDS_Shape aBody  = BRepAlgoAPI_Fuse(aPlate, aBall).Shape();
  std::vector<TopoDS_Edge> aFoot;
  for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    double     aFirst, aLast;
    const auto aCurve = BRep_Tool::Curve(TopoDS::Edge(anExp.Current()), aFirst, aLast);
    if (aCurve.IsNull())
    {
      continue;
    }
    const gp_Pnt aMid = aCurve->Value(0.37 * aFirst + 0.63 * aLast);
    if (std::abs(aMid.Z()) < 1.e-6 && std::hypot(aMid.X() - 9.0, aMid.Y()) < 10.5)
    {
      aFoot.push_back(TopoDS::Edge(anExp.Current()));
    }
  }
  ASSERT_FALSE(aFoot.empty());
  const auto aSharp = [&](const BlendFunc_SectionFamily& theFamily) {
    BRepFilletAPI_MakeFillet aFillet(aBody);
    aFillet.Add(2.0, aFoot.front());
    for (int i = 1; i <= aFillet.NbContours(); i++)
    {
      aFillet.SetSection(theFamily, i);
    }
    aFillet.Build();
    return aFillet.IsDone() && BRepCheck_Analyzer(aFillet.Shape()).IsValid() ? SharpEdges(aFillet.Shape()) : -1;
  };
  const int anArc = aSharp(BlendFunc_SectionFamily());
  ASSERT_GE(anArc, 0);
  for (const double aRho : {0.3, 0.5, 0.7})
  {
    BlendFunc_SectionFamily aConic;
    aConic.Kind = BlendFunc_ConicSection;
    aConic.Rho  = aRho;
    EXPECT_EQ(aSharp(aConic), anArc) << "a conic of " << aRho;
  }
  BlendFunc_SectionFamily aSmooth;
  aSmooth.Kind = BlendFunc_CurvatureContinuousSection;
  EXPECT_EQ(aSharp(aSmooth), anArc);
}

// A corner of three chamfers standing back from its vertex is filled by a patch: the body valid,
// as many faces as the flat corner, less material left than the flat corner.
TEST(ChFi3d_BuilderTest, CornerOfChamfersStandsBackFilledByAPatch)
{
  const TopoDS_Shape             aBox    = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  const std::vector<TopoDS_Edge> aCorner = EdgesAt(aBox, gp_Pnt(10.0, 10.0, 10.0));
  ASSERT_EQ(aCorner.size(), 3u);
  const auto aBevelled = [&](const double theSetback, int& theFaces) {
    BRepFilletAPI_MakeChamfer aChamfer(aBox);
    aChamfer.SetCornerSetback(theSetback);
    for (const TopoDS_Edge& anEdge : aCorner)
    {
      aChamfer.Add(2.0, anEdge);
    }
    aChamfer.Build();
    if (!aChamfer.IsDone() || !BRepCheck_Analyzer(aChamfer.Shape()).IsValid())
    {
      return -1.0;
    }
    int aCount = 0;
    for (TopExp_Explorer anExp(aChamfer.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
    {
      aCount++;
    }
    theFaces = aCount;
    return Volume(aChamfer.Shape());
  };
  int          aFlatFaces = 0;
  int          aBackFaces = 0;
  const double aFlat      = aBevelled(0.0, aFlatFaces);
  const double aBack      = aBevelled(4.0, aBackFaces);
  ASSERT_GT(aFlat, 0.0);
  ASSERT_GT(aBack, 0.0);
  EXPECT_EQ(aBackFaces, aFlatFaces);
  EXPECT_LT(aBack, aFlat);
}

// A convex and a concave edge alone at the foot of the inside corner of an L, chamfered: the corner
// lays its patch beside the third edge, which has no bevel of its own, and the body is valid.
TEST(ChFi3d_BuilderTest, ChamferCornerBesideAnEdgeWithNoBevel)
{
  const TopoDS_Shape aBlock = BRepPrimAPI_MakeBox(20.0, 20.0, 10.0).Shape();
  const TopoDS_Shape aCut   = BRepPrimAPI_MakeBox(gp_Pnt(10.0, 10.0, -1.0), gp_Pnt(21.0, 21.0, 11.0)).Shape();
  const TopoDS_Shape anL    = BRepAlgoAPI_Cut(aBlock, aCut).Shape();
  const TopoDS_Edge  anInner = EdgeThrough(anL, gp_Pnt(10.0, 10.0, 5.0));
  const TopoDS_Edge  aBottom = EdgeThrough(anL, gp_Pnt(15.0, 10.0, 0.0));
  ASSERT_FALSE(anInner.IsNull());
  ASSERT_FALSE(aBottom.IsNull());
  BRepFilletAPI_MakeChamfer aChamfer(anL);
  aChamfer.Add(1.0, anInner);
  aChamfer.Add(1.0, aBottom);
  aChamfer.Build();
  ASSERT_TRUE(aChamfer.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aChamfer.Shape()).IsValid());
}

// A fillet the faces cannot hold fails with the words of its failure kept beside its contour:
// kept on its surface, R50 on a top edge of a cube of 10 leaves nothing - the cylinder tangent to
// the front and the top, its axis at (y 50, z -40), passes 6.6 outside the nearest edge of the
// cube.
TEST(ChFi3d_BuilderTest, FailedContourKeepsItsWords)
{
  const TopoDS_Shape       aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepFilletAPI_MakeFillet aFillet(aBox);
  aFillet.SetOverflow(ChFi3d_KeepSurface);
  aFillet.Add(50.0, EdgeThrough(aBox, gp_Pnt(5.0, 0.0, 10.0)));
  aFillet.Build();
  ASSERT_FALSE(aFillet.IsDone());
  ASSERT_GE(aFillet.NbFaultyContours(), 1);
  const int aContour = aFillet.FaultyContour(1);
  EXPECT_GE(aContour, 1);
  EXPECT_LE(aContour, aFillet.NbContours());
}

// An edge asked again, the tangent propagation off, keeps its contour as it was - a contour of it and
// the arc going on tangent from it, both asked: the number of the contour and the section set on it.
TEST(ChFi3d_BuilderTest, EdgeAskedAgainKeepsItsContourAndItsSection)
{
  const TopoDS_Shape aRounded = RoundedBox();
  const TopoDS_Edge  aTop     = EdgeThrough(aRounded, gp_Pnt(7.5, 20.0, 20.0));
  TopoDS_Edge        anArc;
  for (const TopoDS_Edge& anEdge : EdgesAt(aRounded, gp_Pnt(15.0, 20.0, 20.0)))
  {
    if (BRepAdaptor_Curve(anEdge).GetType() == GeomAbs_Circle)
    {
      anArc = anEdge;
    }
  }
  const TopoDS_Edge aSide = EdgeThrough(aRounded, gp_Pnt(0.0, 10.0, 20.0));
  ASSERT_FALSE(aTop.IsNull());
  ASSERT_FALSE(anArc.IsNull());
  ASSERT_FALSE(aSide.IsNull());
  BlendFunc_SectionFamily aConic;
  aConic.Kind = BlendFunc_ConicSection;
  aConic.Rho  = 0.3;
  // the rounding of the side, the top and the arc, the contour of the top a conic; asked again or not
  const auto aRound = [&](const bool theAgain, int& theContours) {
    BRepFilletAPI_MakeFillet aFillet(aRounded);
    aFillet.SetTangentPropagation(false);
    aFillet.Add(1.0, aSide);
    aFillet.Add(1.0, aTop);
    aFillet.Add(1.0, anArc);
    const int aContour = aFillet.Contour(aTop);
    EXPECT_EQ(aFillet.Contour(anArc), aContour);
    aFillet.SetSection(aConic, aContour);
    if (theAgain)
    {
      aFillet.Add(1.0, aTop);
      EXPECT_EQ(aFillet.Contour(aTop), aContour);
    }
    theContours = aFillet.NbContours();
    aFillet.Build();
    return aFillet.IsDone() && BRepCheck_Analyzer(aFillet.Shape()).IsValid() ? Volume(aFillet.Shape()) : -1.0;
  };
  int          aOnce  = 0;
  int          aTwice = 0;
  const double aFirst = aRound(false, aOnce);
  ASSERT_GT(aFirst, 0.0);
  EXPECT_NEAR(aRound(true, aTwice), aFirst, 1.e-9);
  EXPECT_EQ(aTwice, aOnce);
}

// Roundings that run past one another across a face are refused with every one named, each crossing
// or having eaten the face: a plate 20 x 20 x 1.8, every edge rounded R1 - its thickness is less
// than two radii, so the roundings of the top and of the bottom pass each other on its sides. At a
// thickness of two radii they meet on a side eaten whole, which builds
// (EatenFaceIsBuiltExactOrRefused).
TEST(ChFi3d_BuilderTest, RoundingsPastOneAnotherAcrossAFaceAreAllNamed)
{
  const TopoDS_Shape       aPlate = BRepPrimAPI_MakeBox(20.0, 20.0, 1.8).Shape();
  BRepFilletAPI_MakeFillet aFillet(aPlate);
  for (TopExp_Explorer anExp(aPlate, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
  }
  aFillet.Build();
  ASSERT_FALSE(aFillet.IsDone());
  ASSERT_GE(aFillet.NbFaultyContours(), 2);
  for (int i = 1; i <= aFillet.NbFaultyContours(); ++i)
  {
    const int aContour = aFillet.FaultyContour(i);
    ASSERT_GE(aContour, 1);
    ASSERT_LE(aContour, aFillet.NbContours());
    const ChFiDS_ErrorStatus aStatus = aFillet.StripeStatus(aContour);
    EXPECT_TRUE(aStatus == ChFiDS_StripesCross || aStatus == ChFiDS_FaceEaten)
      << "contour " << aContour;
  }
}

// Roundings of a plate 2 thick meeting across its sides: every edge of a plate of 20 x 20 x 2
// rounded R1.05 to R1.3 is not done - the roundings of the top and the bottom edge of a side, each
// over 1, eat the side 2 high whole - and every contour is named by what failed it, crossing or the
// face eaten; R0.5 and R0.99, whose roundings meet only at the corners, are done and sound. Reported
// behaviour: done past the ceiling of the tolerance, no edge named.
TEST(ChFi3d_BuilderTest, RoundingsMeetingAcrossTheSidesOfAPlateAreEachNamedByWhatFailedThem)
{
  for (const double aRadius : {0.5, 0.99})
  {
    const TopoDS_Shape       aPlate = BRepPrimAPI_MakeBox(20.0, 20.0, 2.0).Shape();
    BRepFilletAPI_MakeFillet aFillet(aPlate);
    for (TopExp_Explorer anExp(aPlate, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      aFillet.Add(aRadius, TopoDS::Edge(anExp.Current()));
    }
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "R" << aRadius << " meeting at the corners only";
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "R" << aRadius;
  }
  for (const double aRadius : {1.05, 1.1, 1.2, 1.3})
  {
    const TopoDS_Shape       aPlate = BRepPrimAPI_MakeBox(20.0, 20.0, 2.0).Shape();
    BRepFilletAPI_MakeFillet aFillet(aPlate);
    for (TopExp_Explorer anExp(aPlate, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      aFillet.Add(aRadius, TopoDS::Edge(anExp.Current()));
    }
    aFillet.Build();
    ASSERT_FALSE(aFillet.IsDone()) << "R" << aRadius;
    int aNamed = 0;
    for (int i = 1; i <= aFillet.NbFaultyContours(); ++i)
    {
      const int aContour = aFillet.FaultyContour(i);
      if (aContour >= 1 && aContour <= aFillet.NbContours()
          && (aFillet.StripeStatus(aContour) == ChFiDS_StripesCross
              || aFillet.StripeStatus(aContour) == ChFiDS_FaceEaten))
      {
        ++aNamed;
      }
    }
    EXPECT_EQ(aNamed, aFillet.NbContours()) << "R" << aRadius;
  }
}

// A corner set back past the edge beside it is refused at its vertex with the words of the refusal kept: the three
// edges at a corner of a block of 10 rounded or bevelled 1, set back 9 builds, set back 10 and 11 names the corner and
// says why, and no contour; every edge set back 11 names every corner, each with the same words.
TEST(ChFi3d_BuilderTest, FaultyVertexKeepsTheWordsOfItsRefusal)
{
  const TopoDS_Shape aBlock  = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  const gp_Pnt       aCorner(10.0, 10.0, 10.0);
  const char*        aWords = "a corner set back past the edge beside it";
  for (const bool aRound : {true, false})
  {
    for (const double aSetback : {9.0, 10.0, 11.0})
    {
      BRepFilletAPI_MakeFillet  aFillet(aBlock);
      BRepFilletAPI_MakeChamfer aChamfer(aBlock);
      for (const TopoDS_Edge& anEdge : EdgesAt(aBlock, aCorner))
      {
        if (aRound)
          aFillet.Add(1.0, anEdge);
        else
          aChamfer.Add(1.0, anEdge);
      }
      aFillet.SetCornerSetback(aSetback);
      aChamfer.SetCornerSetback(aSetback);
      if (aRound)
        aFillet.Build();
      else
        aChamfer.Build();
      const bool aDone = aRound ? aFillet.IsDone() : aChamfer.IsDone();
      if (aSetback < 10.0)
      {
        EXPECT_TRUE(aDone) << "set back " << aSetback;
        continue;
      }
      ASSERT_FALSE(aDone) << "set back " << aSetback;
      const int aVertices = aRound ? aFillet.NbFaultyVertices() : aChamfer.NbFaultyVertices();
      ASSERT_EQ(aVertices, 1);
      const TopoDS_Vertex aVertex = aRound ? aFillet.FaultyVertex(1) : aChamfer.FaultyVertex(1);
      EXPECT_LT(BRep_Tool::Pnt(aVertex).Distance(aCorner), 1.e-6);
      const TCollection_AsciiString aSaid =
        aRound ? aFillet.FaultyVertexMessage(1) : aChamfer.FaultyVertexMessage(1);
      EXPECT_STREQ(aSaid.ToCString(), aWords);
      EXPECT_EQ(aRound ? aFillet.NbFaultyContours() : aChamfer.NbFaultyContours(), 0);
    }
  }
  BRepFilletAPI_MakeFillet anEvery(aBlock);
  for (TopExp_Explorer anExp(aBlock, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    anEvery.Add(1.0, TopoDS::Edge(anExp.Current()));
  }
  anEvery.SetCornerSetback(11.0);
  anEvery.Build();
  ASSERT_FALSE(anEvery.IsDone());
  ASSERT_EQ(anEvery.NbFaultyVertices(), 8);
  for (int i = 1; i <= anEvery.NbFaultyVertices(); ++i)
  {
    EXPECT_STREQ(anEvery.FaultyVertexMessage(i).ToCString(), aWords) << "vertex " << i;
  }
}

namespace
{
//! A box rounded on its edges: its sides, the radius, and which edges.
struct EatenCase
{
  const char* What;
  double      X;
  double      Y;
  double      Z;
  double      Radius;
  //! The edge rounded alone, by its index among the edges of the box; every edge, or the top four,
  //! otherwise.
  int Edge;
  //! The volume of the body built exact, mm^3.
  double Exact;
  //! Whether the kernel may refuse it rather than build it exact.
  bool MayRefuse;
};

//! A box of theX x theY x theZ rounded r on every edge: the box shrunk by r on every side swept by
//! a ball of r.
double RoundedEverywhere(const double theX, const double theY, const double theZ, const double theR)
{
  const double a = theX - 2.0 * theR, b = theY - 2.0 * theR, c = theZ - 2.0 * theR;
  return a * b * c + 2.0 * theR * (a * b + b * c + a * c) + M_PI * theR * theR * (a + b + c)
         + 4.0 / 3.0 * M_PI * theR * theR * theR;
}

constexpr int THE_EVERY_EDGE = 0;
constexpr int THE_TOP_FOUR   = -1;
} // namespace

// A face eaten whole by the roundings that meet across it is built exact or refused, never given
// unsound and never left to hang: a plate 20 x 20 x 2 rounded R1 on every edge and one 50 x 50 x 10
// rounded R5 (their sides eaten by the roundings of the top and the bottom) build exact; a cube of
// 10 rounded R5 on its four top edges (its top eaten to a point) is refused or exact, 1000 - 1000 /
// 6 (the body a radius short, 4.9999999, measures 833.333339); a cube of 10 rounded R10 on one edge
// (both faces of the edge eaten) is refused or a quarter disc of 10 drawn 10 long, pi 100 / 4 x 10.
TEST(ChFi3d_BuilderTest, EatenFaceIsBuiltExactOrRefused)
{
  std::vector<EatenCase> aCases = {
    {"plate R1 every edge",
     20.0,
     20.0,
     2.0,
     1.0,
     THE_EVERY_EDGE,
     RoundedEverywhere(20.0, 20.0, 2.0, 1.0),
     false},
    {"cube four top R5", 10.0, 10.0, 10.0, 5.0, THE_TOP_FOUR, 833.333333, true},
    {"plate 50 R5 every edge",
     50.0,
     50.0,
     10.0,
     5.0,
     THE_EVERY_EDGE,
     RoundedEverywhere(50.0, 50.0, 10.0, 5.0),
     false},
  };
  for (int anEdge = 1; anEdge <= 12; ++anEdge)
  {
    aCases.push_back(
      {"cube one edge R10", 10.0, 10.0, 10.0, 10.0, anEdge, M_PI * 100.0 / 4.0 * 10.0, false});
  }
  for (const EatenCase& aCase : aCases)
  {
    const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(aCase.X, aCase.Y, aCase.Z).Shape();
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
    TopExp::MapShapes(aBox, TopAbs_EDGE, anEdges);
    BRepFilletAPI_MakeFillet aFillet(aBox);
    for (int i = 1; i <= anEdges.Extent(); ++i)
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anEdges(i));
      BRepAdaptor_Curve  aCurve(anEdge);
      const gp_Pnt aMid   = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      const bool   aTaken = aCase.Edge == THE_EVERY_EDGE || aCase.Edge == i
                            || (aCase.Edge == THE_TOP_FOUR && std::abs(aMid.Z() - aCase.Z) < 1.e-9);
      if (aTaken)
      {
        aFillet.Add(aCase.Radius, anEdge);
      }
    }
    aFillet.Build();
    if (!aFillet.IsDone())
    {
      EXPECT_TRUE(aCase.MayRefuse) << aCase.What << ": refused, and the kernel builds it";
      continue;
    }
    const TopoDS_Shape& aResult = aFillet.Shape();
    EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid())
      << aCase.What << " edge " << aCase.Edge << ": unsound";
    EXPECT_NEAR(Volume(aResult), aCase.Exact, 1.e-4) << aCase.What << " edge " << aCase.Edge;
  }
}

// Blends that reach the edge the other rounds are not merged into one: a wall 20 x 2 x 10, both
// edges of its top rounded R2 (its thickness) - the line of each lands on the other edge - meet in
// a ridge along the middle of the top, the wall with the upper half of the lens of the two circles,
// 20 (16 + 4 pi / 3 - sqrt 3) mm^3; rounded R1 (half its thickness) they meet in the middle of the
// top, a half-round of 400 - 20 (4 - pi) / 2 mm^3. Reported behaviour: the merge kept one rounding,
// the body of one edge asked.
TEST(ChFi3d_BuilderTest, BlendsReachingTheEdgeTheOtherRoundsMeetInARidge)
{
  const TopoDS_Shape aWall = BRepPrimAPI_MakeBox(20.0, 2.0, 10.0).Shape();
  for (const double aRadius : {1.0, 2.0})
  {
    BRepFilletAPI_MakeFillet aFillet(aWall);
    for (TopExp_Explorer anExp(aWall, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
      BRepAdaptor_Curve  aCurve(anEdge);
      const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      if (std::abs(aMid.Z() - 10.0) < 1.e-9 && std::abs(aMid.X() - 10.0) < 1.e-9)
      {
        aFillet.Add(aRadius, anEdge);
      }
    }
    ASSERT_EQ(aFillet.NbContours(), 2);
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << "R" << aRadius;
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid()) << "R" << aRadius;
    const double aKept = aRadius == 2.0 ? 20.0 * (16.0 + 4.0 * M_PI / 3.0 - std::sqrt(3.0))
                                        : 400.0 - 20.0 * (4.0 - M_PI) / 2.0;
    EXPECT_NEAR(Volume(aFillet.Shape()), aKept, 1.e-4) << "R" << aRadius;
  }
}

namespace
{
//! The share of the square of a radius a convex rounding of a right corner takes off.
constexpr double THE_ROUND_SHARE = 1.0 - M_PI / 4.0;

//! The edge of theShape whose ends are theA and theB, either way round.
TopoDS_Edge EdgeBetween(const TopoDS_Shape& theShape, const gp_Pnt& theA, const gp_Pnt& theB)
{
  for (TopExp_Explorer anExp(theShape, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    const gp_Pnt       aFirst = BRep_Tool::Pnt(TopExp::FirstVertex(anEdge));
    const gp_Pnt       aLast  = BRep_Tool::Pnt(TopExp::LastVertex(anEdge));
    if ((aFirst.Distance(theA) < 1.e-6 && aLast.Distance(theB) < 1.e-6)
        || (aFirst.Distance(theB) < 1.e-6 && aLast.Distance(theA) < 1.e-6))
    {
      return anEdge;
    }
  }
  return TopoDS_Edge();
}

//! A block 20 x 20 x 10 with a groove theWidth wide and 5 deep along Y in the middle of its top.
TopoDS_Shape Slot(const double theWidth)
{
  return BRepAlgoAPI_Cut(
           BRepPrimAPI_MakeBox(20.0, 20.0, 10.0).Shape(),
           BRepPrimAPI_MakeBox(gp_Pnt(10.0 - theWidth / 2.0, -1.0, 5.0), theWidth, 22.0, 6.0)
             .Shape())
    .Shape();
}

//! A base 20 x 20 x 3 with a rib theThickness thick and 7 high along Y in its middle.
TopoDS_Shape Rib(const double theThickness)
{
  return BRepAlgoAPI_Fuse(
           BRepPrimAPI_MakeBox(20.0, 20.0, 3.0).Shape(),
           BRepPrimAPI_MakeBox(gp_Pnt(10.0 - theThickness / 2.0, 0.0, 3.0), theThickness, 20.0, 7.0)
             .Shape())
    .Shape();
}

//! A block 20 x 20 x 5 with a step 3 high on its half x < 10.
TopoDS_Shape Step()
{
  return BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(20.0, 20.0, 5.0).Shape(),
                          BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 5.0), 10.0, 20.0, 3.0).Shape())
    .Shape();
}

//! A line along Y at theX, theZ, from 0 to 20.
struct AlongY
{
  double X;
  double Z;
};

//! A cell of the matrix: the body, the edges along Y blended and at what size, rounded or bevelled,
//! the volume worked out, and whether the kernel may refuse it rather than build it exact.
struct EatenCell
{
  const char*         What;
  TopoDS_Shape        Body;
  std::vector<AlongY> Edges;
  double              Size;
  bool                Bevel;
  double              Change;
  bool                MayRefuse;
};
} // namespace

// A rounding that lands on the edge opposite builds exact: an L-step (0,0) (30,0) (30,6) (4,6)
// (4,10) (0,10) drawn 20 along Z, the edge of its narrow riser at (0, 10) rounded R4 - landing on
// the edge at (4, 10) across the top 4 wide - leaves 3920 - 320 (1 - pi/4) = 3851.327412, bevelled
// 4 leaves 3760. The faces copied over the edge they share keep the orientation of their wire: a
// wire turned over gives an area of -100 on a cube of 10 rounded R10 at an edge of a reversed face,
// and the rounding is refused.
TEST(ChFi3d_BuilderTest, ARoundingThatLandsOnTheEdgeOppositeBuildsExact)
{
  BRepBuilderAPI_MakePolygon anOutline;
  for (const gp_Pnt& aCorner : {gp_Pnt(0, 0, 0),
                                gp_Pnt(30, 0, 0),
                                gp_Pnt(30, 6, 0),
                                gp_Pnt(4, 6, 0),
                                gp_Pnt(4, 10, 0),
                                gp_Pnt(0, 10, 0)})
  {
    anOutline.Add(aCorner);
  }
  anOutline.Close();
  const TopoDS_Shape aStep =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(anOutline.Wire()).Face(), gp_Vec(0.0, 0.0, 20.0))
      .Shape();
  TopoDS_Edge aRiser;
  for (TopExp_Explorer anExp(aStep, TopAbs_EDGE); anExp.More() && aRiser.IsNull(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))
          .Distance(gp_Pnt(0.0, 10.0, 10.0))
        < 1.e-7)
    {
      aRiser = TopoDS::Edge(anExp.Current());
    }
  }
  ASSERT_FALSE(aRiser.IsNull());
  BRepFilletAPI_MakeFillet aRound(aStep);
  aRound.Add(4.0, aRiser);
  aRound.Build();
  ASSERT_TRUE(aRound.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aRound.Shape()).IsValid());
  EXPECT_NEAR(Volume(aRound.Shape()), 3920.0 - 320.0 * (1.0 - M_PI / 4.0), 1.e-4);
  BRepFilletAPI_MakeChamfer aBevel(aStep);
  aBevel.Add(4.0, aRiser);
  aBevel.Build();
  ASSERT_TRUE(aBevel.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aBevel.Shape()).IsValid());
  EXPECT_NEAR(Volume(aBevel.Shape()), 3760.0, 1.e-4);
}

// The cells of a face eaten whole by blends, each built exact or refused, never unsound: a slot 4
// wide, its two bottom edges rounded R1, R1.99 and R2 (the bottom eaten) take 2 R^2 (1 - pi/4) 20
// more, one edge R4 (the width) as much; R2.01 (past the bottom) may be refused; a rib 2 thick, its
// two top edges rounded R0.5, R0.99, R1 (the top eaten) take as much off, R1.01 and the top
// bevelled 1 from both sides may be refused; one top edge R2 (the thickness) and its foot R7 (the
// height) build; a step 3 high, its top R2.99 and R3 (the riser eaten), its foot R3, its top
// bevelled 3, and its top and foot R1.5 each (an S, the riser eaten from both sides) build; a cube
// of 10, two parallel edges of its top R5, builds 1000 - 2 x 25 (1 - pi/4) 10.
TEST(ChFi3d_BuilderTest, EatenFaceCellsOfTheMatrixBuildExactOrRefuse)
{
  const double           s = THE_ROUND_SHARE;
  std::vector<EatenCell> aCells;
  for (const double aRadius : {1.0, 1.99, 2.0})
  {
    aCells.push_back({"slot bottom both",
                      Slot(4.0),
                      {{8.0, 5.0}, {12.0, 5.0}},
                      aRadius,
                      false,
                      2 * aRadius * aRadius * s * 20,
                      false});
  }
  aCells.push_back({"slot bottom both R2.01",
                    Slot(4.0),
                    {{8.0, 5.0}, {12.0, 5.0}},
                    2.01,
                    false,
                    2 * 2.01 * 2.01 * s * 20,
                    true});
  aCells.push_back({"slot bottom one R4", Slot(4.0), {{8.0, 5.0}}, 4.0, false, 16 * s * 20, false});
  for (const double aRadius : {0.5, 0.99, 1.0})
  {
    aCells.push_back({"rib top both",
                      Rib(2.0),
                      {{9.0, 10.0}, {11.0, 10.0}},
                      aRadius,
                      false,
                      -2 * aRadius * aRadius * s * 20,
                      false});
  }
  aCells.push_back({"rib top both R1.01",
                    Rib(2.0),
                    {{9.0, 10.0}, {11.0, 10.0}},
                    1.01,
                    false,
                    -2 * 1.01 * 1.01 * s * 20,
                    true});
  aCells.push_back({"rib top both bevelled 1",
                    Rib(2.0),
                    {{9.0, 10.0}, {11.0, 10.0}},
                    1.0,
                    true,
                    -2 * 0.5 * 20,
                    true});
  aCells.push_back({"rib top one R2", Rib(2.0), {{9.0, 10.0}}, 2.0, false, -4 * s * 20, false});
  aCells.push_back({"rib foot one R7", Rib(2.0), {{9.0, 3.0}}, 7.0, false, 49 * s * 20, false});
  for (const double aRadius : {2.99, 3.0})
  {
    aCells.push_back(
      {"step top", Step(), {{10.0, 8.0}}, aRadius, false, -aRadius * aRadius * s * 20, false});
  }
  aCells.push_back({"step foot R3", Step(), {{10.0, 5.0}}, 3.0, false, 9 * s * 20, false});
  aCells.push_back({"step top bevelled 3", Step(), {{10.0, 8.0}}, 3.0, true, -4.5 * 20, false});
  aCells.push_back(
    {"step top and foot R1.5", Step(), {{10.0, 8.0}, {10.0, 5.0}}, 1.5, false, 0.0, false});
  for (const EatenCell& aCell : aCells)
  {
    const double aBefore = Volume(aCell.Body);
    TopoDS_Shape aResult;
    bool         aDone    = false;
    const auto   anEdgeOf = [&](const AlongY& theAt) {
      return EdgeBetween(aCell.Body, gp_Pnt(theAt.X, 0.0, theAt.Z), gp_Pnt(theAt.X, 20.0, theAt.Z));
    };
    if (aCell.Bevel)
    {
      BRepFilletAPI_MakeChamfer aChamfer(aCell.Body);
      for (const AlongY& anAt : aCell.Edges)
      {
        ASSERT_FALSE(anEdgeOf(anAt).IsNull()) << aCell.What;
        aChamfer.Add(aCell.Size, anEdgeOf(anAt));
      }
      aChamfer.Build();
      aDone = aChamfer.IsDone();
      if (aDone)
      {
        aResult = aChamfer.Shape();
      }
    }
    else
    {
      BRepFilletAPI_MakeFillet aFillet(aCell.Body);
      for (const AlongY& anAt : aCell.Edges)
      {
        ASSERT_FALSE(anEdgeOf(anAt).IsNull()) << aCell.What;
        aFillet.Add(aCell.Size, anEdgeOf(anAt));
      }
      aFillet.Build();
      aDone = aFillet.IsDone();
      if (aDone)
      {
        aResult = aFillet.Shape();
      }
    }
    if (!aDone)
    {
      EXPECT_TRUE(aCell.MayRefuse) << aCell.What << " " << aCell.Size << ": refused";
      continue;
    }
    EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid())
      << aCell.What << " " << aCell.Size << ": unsound";
    EXPECT_NEAR(Volume(aResult) - aBefore, aCell.Change, 1.e-4) << aCell.What << " " << aCell.Size;
  }
  const TopoDS_Shape       aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  BRepFilletAPI_MakeFillet aTwo(aBox);
  aTwo.Add(5.0, EdgeBetween(aBox, gp_Pnt(0.0, 0.0, 10.0), gp_Pnt(10.0, 0.0, 10.0)));
  aTwo.Add(5.0, EdgeBetween(aBox, gp_Pnt(0.0, 10.0, 10.0), gp_Pnt(10.0, 10.0, 10.0)));
  aTwo.Build();
  ASSERT_TRUE(aTwo.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aTwo.Shape()).IsValid());
  EXPECT_NEAR(Volume(aTwo.Shape()), 1000.0 - 2 * 25 * s * 10, 1.e-4);
}

// The 22 edges where the blades of a fan meet its hub, rounded R1 at once: a side on a blade runs
// off it onto the blade's top while the side on the hub goes on over a tangent edge. Walked on its
// face extended past that wall, 10 of the 20 contours are refused (WalkingFailure) where the walk
// of OCCT 8.0.1 builds them all; built again ended as the walk ends them, the body is sound and
// holds 13375.2064 mm^3 (the walk of OCCT 8.0.1 13375.0467). The body is a sample not distributed:
// read from the folder QYM_BLEND_SAMPLES names (a compound of the body and of the edges), the test
// is passed over without it.
TEST(ChFi3d_BuilderTest, TheBladesOfAFanRoundedIntoItsHubAreBuiltWhereASideRunsOffOntoABladeTop)
{
  const Sample aRead = ReadSample("cooler-blades-r1.brp");
  if (!aRead.Missing.empty())
  {
    GTEST_SKIP() << aRead.Missing;
  }
  const TopoDS_Shape aSample = aRead.Shape;
  TopoDS_Iterator    aPart(aSample);
  const TopoDS_Shape aBody = aPart.Value();
  aPart.Next();
  BRepFilletAPI_MakeFillet aFillet(aBody);
  int                      anAsked = 0;
  for (TopoDS_Iterator anEdge(aPart.Value()); anEdge.More(); anEdge.Next(), ++anAsked)
  {
    aFillet.Add(1.0, TopoDS::Edge(anEdge.Value()));
  }
  ASSERT_EQ(anAsked, 22);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone()) << aFillet.NbFaultyContours() << " of " << aFillet.NbContours()
                                << " contours refused";
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  EXPECT_NEAR(Volume(aFillet.Shape()), 13375.2064, 1.e-3);
}

// Two sets of edges apart, rounded together, are refused with what failed named within what was
// asked: the body of FreeCAD issue 33432, the four edges of two of its eight like plane faces
// rounded R1 at once (each face alone builds), crossed at the corners of the sets - the contours
// named came past the count, 9 and 11 of 8, with no words; now the result is refused as a face
// eaten, all 8 contours named. Every contour named stands within the count, and a vertex named has
// its words. The body is a sample not distributed: read from the folder QYM_BLEND_SAMPLES names,
// the test is passed over without it.
TEST(ChFi3d_BuilderTest, SetsApartRoundedTogetherNameWhatFailedWithinTheCount)
{
  const Sample aRead = ReadSample("fc33432.brp");
  if (!aRead.Missing.empty())
  {
    GTEST_SKIP() << aRead.Missing;
  }
  const TopoDS_Shape                                            aBody = aRead.Shape;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aBody, TopAbs_FACE, aFaces);
  ASSERT_GE(aFaces.Extent(), 10);
  BRepFilletAPI_MakeFillet aFillet(aBody);
  for (const int aFace : {9, 10})
  {
    for (TopExp_Explorer anExp(aFaces(aFace), TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      if (aFillet.Contour(TopoDS::Edge(anExp.Current())) == 0)
      {
        aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
      }
    }
  }
  aFillet.Build();
  if (aFillet.IsDone())
  {
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
    return;
  }
  EXPECT_GT(aFillet.NbFaultyContours() + aFillet.NbFaultyVertices(), 0)
    << "refused, and nothing named";
  for (int i = 1; i <= aFillet.NbFaultyContours(); ++i)
  {
    EXPECT_GE(aFillet.FaultyContour(i), 1);
    EXPECT_LE(aFillet.FaultyContour(i), aFillet.NbContours()) << "a contour named past the count";
  }
  for (int i = 1; i <= aFillet.NbFaultyVertices(); ++i)
  {
    EXPECT_FALSE(aFillet.FaultyVertexMessage(i).IsEmpty()) << "a vertex named with no words";
  }
}

// The two sets apart rounded together build as each builds alone: the edges of faces 9 and 10 of the
// body of the report, rounded R1 together, come out done and sound, and take off what each set takes
// off alone - they stand apart, so their gains add up: V0 + (V9 - V0) + (V10 - V0). Red: refused
// together, every contour named, while each set alone builds.
TEST(ChFi3d_BuilderTest, SetsApartRoundedTogetherBuildAsEachAlone)
{
  const Sample aRead = ReadSample("fc33432.brp");
  if (!aRead.Missing.empty())
  {
    GTEST_SKIP() << aRead.Missing;
  }
  const TopoDS_Shape                                            aBody = aRead.Shape;
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aFaces;
  TopExp::MapShapes(aBody, TopAbs_FACE, aFaces);
  ASSERT_GE(aFaces.Extent(), 10);
  const auto rounded = [&](std::initializer_list<int> theFaces) -> TopoDS_Shape {
    BRepFilletAPI_MakeFillet aFillet(aBody);
    for (const int aFace : theFaces)
    {
      for (TopExp_Explorer anExp(aFaces(aFace), TopAbs_EDGE); anExp.More(); anExp.Next())
      {
        if (aFillet.Contour(TopoDS::Edge(anExp.Current())) == 0)
        {
          aFillet.Add(1.0, TopoDS::Edge(anExp.Current()));
        }
      }
    }
    aFillet.Build();
    return aFillet.IsDone() ? aFillet.Shape() : TopoDS_Shape();
  };
  const TopoDS_Shape aNine = rounded({9});
  const TopoDS_Shape aTen  = rounded({10});
  ASSERT_FALSE(aNine.IsNull()) << "face 9 alone";
  ASSERT_FALSE(aTen.IsNull()) << "face 10 alone";
  const TopoDS_Shape aBoth = rounded({9, 10});
  ASSERT_FALSE(aBoth.IsNull()) << "the two sets together refused";
  EXPECT_TRUE(BRepCheck_Analyzer(aBoth).IsValid());
  const double aV0 = Volume(aBody);
  EXPECT_NEAR(Volume(aBoth), aV0 + (Volume(aNine) - aV0) + (Volume(aTen) - aV0), 1.e-4 * aV0);
}

// A rounding and a bevel stopped at the end of a line that goes on tangent into an arc are cut
// square there, by a flat cap across the spine: the top edge (7.5, 20, 20) of the box of 20 with
// its upright at (20, 20) rounded R5, rounded R1 alone, takes off its section times its length,
// 7889.480054 left (a bevel of 1: 7885.199082), and a face with its normal along -X stands at
// x = 15 of the area of the section, A = 0.214602 (a bevel: 0.5). Red: the end ran out along the
// arc in a patch, -0.08789 (bevel -0.18721) more taken.
TEST(ChFi3d_BuilderTest, StoppedEndIsCutSquareByAFlatCap)
{
  const TopoDS_Shape aRounded = RoundedBox();
  const TopoDS_Edge  aTop     = EdgeThrough(aRounded, gp_Pnt(7.5, 20.0, 20.0));
  ASSERT_FALSE(aTop.IsNull());
  struct Asked
  {
    bool   isBevel;
    double myLeft;
    double myCap;
  };
  for (const Asked& anAsked : {Asked{false, 7889.480054, 0.214602}, Asked{true, 7885.199082, 0.5}})
  {
    TopoDS_Shape aMade;
    if (anAsked.isBevel)
    {
      BRepFilletAPI_MakeChamfer aChamfer(aRounded);
      aChamfer.SetTangentPropagation(false);
      aChamfer.Add(1.0, aTop);
      aChamfer.Build();
      ASSERT_TRUE(aChamfer.IsDone());
      aMade = aChamfer.Shape();
    }
    else
    {
      BRepFilletAPI_MakeFillet aFillet(aRounded);
      aFillet.SetTangentPropagation(false);
      aFillet.Add(1.0, aTop);
      aFillet.Build();
      ASSERT_TRUE(aFillet.IsDone());
      aMade = aFillet.Shape();
    }
    EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid());
    EXPECT_NEAR(Volume(aMade), anAsked.myLeft, 1.e-6) << (anAsked.isBevel ? "the bevel" : "the rounding");
    // the cap: a face across the spine at its stopped end, its normal along -X
    double aCap = 0.0;
    for (TopExp_Explorer anExp(aMade, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Face   aFace = TopoDS::Face(anExp.Current());
      GProp_GProps        aProps;
      BRepGProp::SurfaceProperties(aFace, aProps);
      const gp_Pnt        aMid = aProps.CentreOfMass();
      BRepAdaptor_Surface aSurf(aFace);
      BRepLProp_SLProps   aLProps(aSurf,
                                0.5 * (aSurf.FirstUParameter() + aSurf.LastUParameter()),
                                0.5 * (aSurf.FirstVParameter() + aSurf.LastVParameter()),
                                1,
                                1.e-9);
      if (std::abs(aMid.X() - 15.0) < 1.e-6 && aLProps.IsNormalDefined()
          && std::abs(std::abs(aLProps.Normal().X()) - 1.0) < 1.e-9)
      {
        aCap += aProps.Mass();
        // the cap meets the blend and the faces at an angle: none of its edges is coded continuous,
        // or the edge could not be blended afterwards
        NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
          anEdgeFaces;
        TopExp::MapShapesAndAncestors(aMade, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
        for (TopExp_Explorer anEdges(aFace, TopAbs_EDGE); anEdges.More(); anEdges.Next())
        {
          const TopoDS_Edge& anEdge = TopoDS::Edge(anEdges.Current());
          if (BRep_Tool::Degenerated(anEdge))
          {
            continue;
          }
          for (const TopoDS_Shape& anOther : anEdgeFaces.FindFromKey(anEdge))
          {
            if (!anOther.IsSame(aFace))
            {
              EXPECT_EQ(BRep_Tool::Continuity(anEdge, aFace, TopoDS::Face(anOther)), GeomAbs_C0)
                << (anAsked.isBevel ? "an edge of the cap of the bevel" : "an edge of the cap of the rounding");
            }
          }
        }
      }
    }
    EXPECT_NEAR(aCap, anAsked.myCap, 1.e-6) << (anAsked.isBevel ? "the cap of the bevel" : "the cap of the rounding");
  }
}

// A part of an edge rounds between flat caps: the top front edge of a block 20 x 10 x 10, made of
// three blocks fused at x = 5 and x = 15 so that the edge stands in three pieces in one line, its
// middle piece rounded R1 alone, takes off the section A = 1 - pi/4 times 10 - 1997.853982 left -
// and is closed by two caps of area A, square to the edge at x = 5 and x = 15. Both sides of each
// cap run along the edges the fused faces meet at.
TEST(ChFi3d_BuilderTest, APartOfAnEdgeSplitAtTwoVerticesRoundsBetweenFlatCaps)
{
  BRepAlgoAPI_Fuse aLeft(BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 0.0), 5.0, 10.0, 10.0).Shape(),
                         BRepPrimAPI_MakeBox(gp_Pnt(5.0, 0.0, 0.0), 10.0, 10.0, 10.0).Shape());
  ASSERT_TRUE(aLeft.IsDone());
  BRepAlgoAPI_Fuse aBlock(aLeft.Shape(), BRepPrimAPI_MakeBox(gp_Pnt(15.0, 0.0, 0.0), 5.0, 10.0, 10.0).Shape());
  ASSERT_TRUE(aBlock.IsDone());
  const TopoDS_Edge aMiddle = EdgeThrough(aBlock.Shape(), gp_Pnt(10.0, 0.0, 10.0));
  ASSERT_FALSE(aMiddle.IsNull());
  BRepFilletAPI_MakeFillet aFillet(aBlock.Shape());
  aFillet.SetTangentPropagation(false);
  aFillet.Add(1.0, aMiddle);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  const TopoDS_Shape aMade = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid());
  const double anArea = 1.0 - M_PI / 4.0;
  EXPECT_NEAR(Volume(aMade), 2000.0 - 10.0 * anArea, 1.e-6);
  double aCaps[2] = {0.0, 0.0};
  for (TopExp_Explorer anExp(aMade, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    const gp_Pnt aMid = aProps.CentreOfMass();
    // a cap stands in the plane across the edge, its middle inside the corner the rounding took off
    if (aMid.Y() < 1.0 && aMid.Z() > 9.0)
    {
      for (int aCap = 0; aCap < 2; ++aCap)
      {
        if (std::abs(aMid.X() - (aCap == 0 ? 5.0 : 15.0)) < 1.e-6)
        {
          aCaps[aCap] += aProps.Mass();
        }
      }
    }
  }
  EXPECT_NEAR(aCaps[0], anArea, 1.e-6) << "the cap at x = 5";
  EXPECT_NEAR(aCaps[1], anArea, 1.e-6) << "the cap at x = 15";
}

namespace
{
//! The body `theBody` with its edge through `theAt` cut by vertices at `theFrom` and `theTo` - its
//! faces left whole - and the middle piece, through `theAt`.
struct SplitEdge
{
  TopoDS_Shape Body;
  TopoDS_Edge  Middle;
};

SplitEdge SplitByVertices(const TopoDS_Shape& theBody, const gp_Pnt& theFrom, const gp_Pnt& theTo, const gp_Pnt& theAt)
{
  BRep_Builder    aBuilder;
  TopoDS_Compound aCuts;
  aBuilder.MakeCompound(aCuts);
  aBuilder.Add(aCuts, BRepBuilderAPI_MakeVertex(theFrom).Vertex());
  aBuilder.Add(aCuts, BRepBuilderAPI_MakeVertex(theTo).Vertex());
  BRepAlgoAPI_Splitter           aSplitter;
  NCollection_List<TopoDS_Shape> anArgs;
  NCollection_List<TopoDS_Shape> aTools;
  anArgs.Append(theBody);
  aTools.Append(aCuts);
  aSplitter.SetArguments(anArgs);
  aSplitter.SetTools(aTools);
  aSplitter.Build();
  return SplitEdge{aSplitter.Shape(), EdgeThrough(aSplitter.Shape(), theAt)};
}
} // namespace

// A part of an edge cut at two vertices inside faces left whole rounds between flat caps: the top
// front edge of a box 20 x 10 x 10 cut at x = 5 and x = 15 by vertices only, its middle rounded R1
// with the tangent chain off, takes off the section 1 - pi/4 over 10 (1997.853982 left), not the
// whole edge (1995.71: the rounding of two planes run on to where its faces end); the inner edge of
// a step - a plate 20 x 20 x 5 with a wall 20 x 5 x 5 on its front - cut the same way and rounded R1
// adds the section over 10 (2502.146018) and is sound, its caps facing the material it adds.
TEST(ChFi3d_BuilderTest, APartOfAnEdgeCutByVerticesInsideWholeFacesRoundsBetweenFlatCaps)
{
  const double    anArea = 1.0 - M_PI / 4.0;
  const SplitEdge aConvex = SplitByVertices(BRepPrimAPI_MakeBox(20.0, 10.0, 10.0).Shape(),
                                            gp_Pnt(5.0, 0.0, 10.0),
                                            gp_Pnt(15.0, 0.0, 10.0),
                                            gp_Pnt(10.0, 0.0, 10.0));
  ASSERT_FALSE(aConvex.Middle.IsNull());
  BRepFilletAPI_MakeFillet aRound(aConvex.Body);
  aRound.SetTangentPropagation(false);
  aRound.Add(1.0, aConvex.Middle);
  aRound.Build();
  ASSERT_TRUE(aRound.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aRound.Shape()).IsValid());
  EXPECT_NEAR(Volume(aRound.Shape()), 2000.0 - 10.0 * anArea, 1.e-6);
  BRepAlgoAPI_Fuse aStep(BRepPrimAPI_MakeBox(20.0, 20.0, 5.0).Shape(),
                         BRepPrimAPI_MakeBox(gp_Pnt(0.0, 0.0, 5.0), 20.0, 5.0, 5.0).Shape());
  ASSERT_TRUE(aStep.IsDone());
  const SplitEdge aConcave =
    SplitByVertices(aStep.Shape(), gp_Pnt(5.0, 5.0, 5.0), gp_Pnt(15.0, 5.0, 5.0), gp_Pnt(10.0, 5.0, 5.0));
  ASSERT_FALSE(aConcave.Middle.IsNull());
  BRepFilletAPI_MakeFillet anInner(aConcave.Body);
  anInner.SetTangentPropagation(false);
  anInner.Add(1.0, aConcave.Middle);
  anInner.Build();
  ASSERT_TRUE(anInner.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(anInner.Shape()).IsValid());
  EXPECT_NEAR(Volume(anInner.Shape()), 2500.0 + 10.0 * anArea, 1.e-6);
}

// A stop where the plane cut across the spine meets a cylinder is capped flat: a quarter disc of
// R10 in YZ extruded 20 along X, the edge where its flat side y = 0 meets its round side (y 0, z
// 10) cut at x = 5 and 15 - by vertices, and by three pieces fused - and its middle blended alone.
// Each cap lies in the plane x = 5 or x = 15, bounded by the section of the round face by that
// plane: a rounding R1 takes A = 50 atan(1/h) - h/2 - acos(-1/9)/2 (h = sqrt 80) = 0.253846091
// across, a bevel 1 A = 0.507714201, 10 long; 1570.796326795 - 10 A left. Run out in a patch,
// each end takes 0.239773 (rounding) and 0.396867 (bevel) too much.
TEST(ChFi3d_BuilderTest, AStopWhereTheCutAcrossTheSpineMeetsACylinderIsCappedFlat)
{
  const auto aQuarter = [](const double theFrom, const double theLength) {
    const TopoDS_Edge aBottom =
      BRepBuilderAPI_MakeEdge(gp_Pnt(theFrom, 0.0, 0.0), gp_Pnt(theFrom, 10.0, 0.0)).Edge();
    const occ::handle<Geom_TrimmedCurve> anArc =
      GC_MakeArcOfCircle(gp_Pnt(theFrom, 10.0, 0.0),
                         gp_Pnt(theFrom, 10.0 / std::sqrt(2.0), 10.0 / std::sqrt(2.0)),
                         gp_Pnt(theFrom, 0.0, 10.0))
        .Value();
    const TopoDS_Edge aRound = BRepBuilderAPI_MakeEdge(anArc).Edge();
    const TopoDS_Edge aSide =
      BRepBuilderAPI_MakeEdge(gp_Pnt(theFrom, 0.0, 10.0), gp_Pnt(theFrom, 0.0, 0.0)).Edge();
    const TopoDS_Face aFace =
      BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(aBottom, aRound, aSide).Wire()).Face();
    return BRepPrimAPI_MakePrism(aFace, gp_Vec(theLength, 0.0, 0.0)).Shape();
  };
  const double h          = std::sqrt(80.0);
  const double aRoundArea = 50.0 * std::atan(1.0 / h) - h / 2.0 - std::acos(-1.0 / 9.0) / 2.0;
  const double aBevelArea = 0.507714201;
  const double aWhole     = M_PI * 100.0 / 4.0 * 20.0;
  // the body cut by vertices, and the body of three pieces fused at x = 5 and 15
  const SplitEdge aByVertices = SplitByVertices(aQuarter(0.0, 20.0),
                                                gp_Pnt(5.0, 0.0, 10.0),
                                                gp_Pnt(15.0, 0.0, 10.0),
                                                gp_Pnt(10.0, 0.0, 10.0));
  TopoDS_Shape    aFused      = BRepAlgoAPI_Fuse(aQuarter(0.0, 5.0), aQuarter(5.0, 10.0)).Shape();
  aFused                      = BRepAlgoAPI_Fuse(aFused, aQuarter(15.0, 5.0)).Shape();
  TopoDS_Edge aFusedMiddle;
  for (TopExp_Explorer anExp(aFused, TopAbs_EDGE); anExp.More() && aFusedMiddle.IsNull();
       anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))
          .Distance(gp_Pnt(10.0, 0.0, 10.0))
        < 1.e-7)
    {
      aFusedMiddle = TopoDS::Edge(anExp.Current());
    }
  }
  ASSERT_FALSE(aByVertices.Middle.IsNull());
  ASSERT_FALSE(aFusedMiddle.IsNull());

  struct Body
  {
    const char*  myName;
    TopoDS_Shape myShape;
    TopoDS_Edge  myMiddle;
  };

  const Body aBodies[] = {{"cut by vertices", aByVertices.Body, aByVertices.Middle},
                          {"three pieces fused", aFused, aFusedMiddle}};
  for (const Body& aBody : aBodies)
  {
    for (const bool isBevel : {false, true})
    {
      TopoDS_Shape aMade;
      if (isBevel)
      {
        BRepFilletAPI_MakeChamfer aBevel(aBody.myShape);
        aBevel.SetTangentPropagation(false);
        aBevel.Add(1.0, aBody.myMiddle);
        aBevel.Build();
        ASSERT_TRUE(aBevel.IsDone()) << aBody.myName << ", bevel";
        aMade = aBevel.Shape();
      }
      else
      {
        BRepFilletAPI_MakeFillet aRound(aBody.myShape);
        aRound.SetTangentPropagation(false);
        aRound.Add(1.0, aBody.myMiddle);
        aRound.Build();
        ASSERT_TRUE(aRound.IsDone()) << aBody.myName << ", rounding";
        aMade = aRound.Shape();
      }
      const double anArea = isBevel ? aBevelArea : aRoundArea;
      EXPECT_TRUE(BRepCheck_Analyzer(aMade).IsValid()) << aBody.myName;
      EXPECT_NEAR(Volume(aMade), aWhole - 10.0 * anArea, 1.e-6)
        << aBody.myName << (isBevel ? ", bevel" : "");
      int aCaps = 0;
      for (TopExp_Explorer anExp(aMade, TopAbs_FACE); anExp.More(); anExp.Next())
      {
        BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
        if (aSurface.GetType() != GeomAbs_Plane
            || std::abs(aSurface.Plane().Axis().Direction().X()) < 1.0 - 1.e-9)
        {
          continue;
        }
        const double anX = aSurface.Plane().Location().X();
        if (std::abs(anX - 5.0) > 1.e-7 && std::abs(anX - 15.0) > 1.e-7)
        {
          continue;
        }
        GProp_GProps aProps;
        BRepGProp::SurfaceProperties(anExp.Current(), aProps);
        if (std::abs(aProps.Mass() - anArea) < 1.e-6)
        {
          ++aCaps;
        }
      }
      EXPECT_EQ(aCaps, 2) << aBody.myName << (isBevel ? ", bevel" : "");
    }
  }
}

// A part of an edge cut by vertices inside whole faces rounds between flat caps with a radius of
// its own at each end: the top front edge of a box 20 x 10 x 10 cut at x = 5 and 15, its middle
// rounded from R1.5 to R2.5 (the kernel's law 1.5 + 3 t^2 - 2 t^3 between two radii), takes off the
// section (1 - pi/4) r^2 integrated over 10: 2000 - (1 - pi/4) 10 (2.25 + 1.5 + 13/35) = 1991.155...
// left, sound. Red: the walk ran past both vertices, inside faces that go on, and both corners failed.
TEST(ChFi3d_BuilderTest, APartOfAnEdgeCutByVerticesInsideWholeFacesTakesAVariedRadius)
{
  const SplitEdge aCut = SplitByVertices(BRepPrimAPI_MakeBox(20.0, 10.0, 10.0).Shape(),
                                         gp_Pnt(5.0, 0.0, 10.0),
                                         gp_Pnt(15.0, 0.0, 10.0),
                                         gp_Pnt(10.0, 0.0, 10.0));
  ASSERT_FALSE(aCut.Middle.IsNull());
  BRepFilletAPI_MakeFillet aRound(aCut.Body);
  aRound.SetTangentPropagation(false);
  aRound.Add(1.0, aCut.Middle);
  aRound.SetRadius(1.5, 2.5, 1, 1);
  aRound.Build();
  ASSERT_TRUE(aRound.IsDone()) << aRound.NbFaultyVertices() << " corners failed";
  EXPECT_TRUE(BRepCheck_Analyzer(aRound.Shape()).IsValid());
  const double aWant = 2000.0 - (1.0 - M_PI / 4.0) * 10.0 * (2.25 + 1.5 + 13.0 / 35.0);
  EXPECT_NEAR(Volume(aRound.Shape()), aWant, 1.e-3);
}

// An arc alone in a tangent chain rounds between its stops: the arc of the rounded upright of the
// box, at (15 + 5/sqrt2, 15 + 5/sqrt2, 20), rounded R1 with the lines on from it not taken, builds
// sound and takes off the section swept round the axis of the upright, 7891.088899 left
// (V0 - A (pi/2)(5 - 0.2234)). Red: the piece from the start of the spine to the arc's KPart had no
// length, was walked and the build failed ("Path failed").
TEST(ChFi3d_BuilderTest, AnArcAloneInATangentChainRounds)
{
  const TopoDS_Shape aRounded = RoundedBox();
  const double       aOff     = 5.0 / std::sqrt(2.0);
  const TopoDS_Edge  anArc    = EdgeThrough(aRounded, gp_Pnt(15.0 + aOff, 15.0 + aOff, 20.0), 1.e-4);
  ASSERT_FALSE(anArc.IsNull());
  BRepFilletAPI_MakeFillet aFillet(aRounded);
  aFillet.SetTangentPropagation(false);
  aFillet.Add(1.0, anArc);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  EXPECT_NEAR(Volume(aFillet.Shape()), 7891.088899, 1.e-5);
}

// Ten concave edges of a part of two profiles extruded both ways and united, rounded R5 - the
// edges whose trace of a rounding misses the face it ends on (the report's: "OneCorner : cap not
// written"): each edge alone and all together build sound, or are refused naming their vertex -
// never thrown. Red: the two sloped edges at (-21, +-21, 8.13) threw alone, and all together threw.
TEST(ChFi3d_BuilderTest, ConcaveEdgesEndingOnAFaceTheirTraceMissesBuildSoundOrNameTheirVertex)
{
  const double aDeg = M_PI / 180.0;
  const double aW   = 42.0;
  const double aL   = 122.0;
  const auto   polyXZ = [](const std::vector<gp_Pnt2d>& thePoints) {
    BRepBuilderAPI_MakePolygon aPolygon;
    for (const gp_Pnt2d& aP : thePoints)
    {
      aPolygon.Add(gp_Pnt(aP.X(), 0.0, aP.Y()));
    }
    aPolygon.Close();
    return BRepBuilderAPI_MakeFace(aPolygon.Wire(), true).Face();
  };
  const auto extrudeBoth = [](const TopoDS_Shape& theFace, double theHalf) {
    gp_Trsf aBack;
    aBack.SetTranslation(gp_Vec(0.0, -theHalf, 0.0));
    const TopoDS_Shape aMoved = BRepBuilderAPI_Transform(theFace, aBack).Shape();
    return BRepPrimAPI_MakePrism(aMoved, gp_Vec(0.0, 2.0 * theHalf, 0.0)).Shape();
  };
  const std::vector<gp_Pnt2d> aBase = {{aW / 2, 0},
                                       {aW / 2 - 80 / std::tan(87 * aDeg), 80},
                                       {-aW / 2 + 80 / std::tan(72 * aDeg), 80},
                                       {-aW / 2, 10},
                                       {-aW / 2, 0}};
  const double aRot = 3 * aDeg;
  const double anOx = -5 - (10 + 32.5) * std::tan(aRot);
  const double anOy = (10 + 32.5) - (aW / 2) * std::tan(aRot);
  std::vector<gp_Pnt2d> aCut;
  for (const gp_Pnt2d& aC : {gp_Pnt2d(-21, -32.5), gp_Pnt2d(21, -32.5), gp_Pnt2d(21, 32.5), gp_Pnt2d(-21, 32.5)})
  {
    aCut.push_back(gp_Pnt2d(anOx + aC.X() * std::cos(aRot) - aC.Y() * std::sin(aRot),
                            anOy + aC.X() * std::sin(aRot) + aC.Y() * std::cos(aRot)));
  }
  const TopoDS_Face  aBaseFace = polyXZ(aBase);
  const TopoDS_Face  aCutFace  = polyXZ(aCut);
  const TopoDS_Shape aProfile1 = BRepAlgoAPI_Cut(aBaseFace, aCutFace).Shape();
  const TopoDS_Shape aProfile2 = BRepAlgoAPI_Common(aBaseFace, aCutFace).Shape();
  const TopoDS_Shape aPart =
    BRepAlgoAPI_Fuse(extrudeBoth(aProfile1, aL / 2), extrudeBoth(aProfile2, 21.0)).Shape();
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> aFacesOf;
  TopExp::MapShapesAndAncestors(aPart, TopAbs_EDGE, TopAbs_FACE, aFacesOf);
  std::vector<TopoDS_Edge> aConcave;
  for (int i = 1; i <= aFacesOf.Extent(); ++i)
  {
    if (aFacesOf(i).Extent() != 2)
    {
      continue;
    }
    const TopoDS_Edge anEdge = TopoDS::Edge(aFacesOf.FindKey(i));
    if (ChFi3d::DefineConnectType(anEdge,
                                  TopoDS::Face(aFacesOf(i).First()),
                                  TopoDS::Face(aFacesOf(i).Last()),
                                  1.e-6,
                                  true)
        == ChFiDS_Concave)
    {
      aConcave.push_back(anEdge);
    }
  }
  ASSERT_EQ(aConcave.size(), 10u);
  const auto heldOrNamed = [](BRepFilletAPI_MakeFillet& theFillet, const std::string& theWhat) {
    try
    {
      theFillet.Build();
    }
    catch (const Standard_Failure& theFailure)
    {
      ADD_FAILURE() << theWhat << ": thrown " << theFailure.what();
      return;
    }
    if (theFillet.IsDone())
    {
      EXPECT_TRUE(BRepCheck_Analyzer(theFillet.Shape()).IsValid()) << theWhat;
    }
    else
    {
      EXPECT_GT(theFillet.NbFaultyVertices() + theFillet.NbFaultyContours(), 0) << theWhat << ": refused unnamed";
    }
  };
  int aBuilt = 0;
  for (size_t i = 0; i < aConcave.size(); ++i)
  {
    BRepFilletAPI_MakeFillet aFillet(aPart);
    aFillet.Add(5.0, aConcave[i]);
    heldOrNamed(aFillet, "edge " + std::to_string(i) + " alone");
    aBuilt += aFillet.IsDone() ? 1 : 0;
  }
  // the eight edges whose trace meets the face they end on build alone
  EXPECT_GE(aBuilt, 8);
  BRepFilletAPI_MakeFillet anAll(aPart);
  for (const TopoDS_Edge& anEdge : aConcave)
  {
    anAll.Add(5.0, anEdge);
  }
  heldOrNamed(anAll, "all ten");
}

// A rounding run out to a point at a stopped end ends there: the upper edge where an upright
// cylinder R5 and a lying one R5 meet, tangent propagation off, rounded R2 by a law of 33 points
// that runs out to nothing over the last 0.1, 0.25 or 0.5 of the edge (a smooth step), built sound
// with no free edge and adding 2.0658704, 1.3266560 and 0.6064441 mm^3: the walk ends the stripe
// at the point the radius runs out to.
TEST(ChFi3d_BuilderTest, AFilletRunOutToAPointAtAStoppedEndEndsThere)
{
  const TopoDS_Shape anUpright = BRepPrimAPI_MakeCylinder(5.0, 20.0).Shape();
  const TopoDS_Shape aLying =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0.0, -10.0, 10.0), gp_Dir(0.0, 1.0, 0.0)), 5.0, 20.0)
      .Shape();
  const TopoDS_Shape aTee = BRepAlgoAPI_Fuse(anUpright, aLying).Shape();
  TopoDS_Edge        anUpper;
  for (TopExp_Explorer anExp(aTee, TopAbs_EDGE); anExp.More() && anUpper.IsNull(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    if (aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))
          .Distance(gp_Pnt(3.536, 3.536, 13.536))
        < 1.e-2)
    {
      anUpper = TopoDS::Edge(anExp.Current());
    }
  }
  ASSERT_FALSE(anUpper.IsNull());
  const double aBefore = Volume(aTee);

  const struct
  {
    double myOver;
    double myAdded;
  } aRows[] = {{0.1, 2.0658704}, {0.25, 1.3266560}, {0.5, 0.6064441}};

  for (const auto& aRow : aRows)
  {
    BRepFilletAPI_MakeFillet aRound(aTee);
    aRound.SetTangentPropagation(false);
    aRound.Add(2.0, anUpper);
    NCollection_Array1<gp_Pnt2d> aLaw(1, 33);
    for (int i = 0; i < 33; ++i)
    {
      const double x = i / 32.0;
      const double t = std::min(1.0, std::max(0.0, (1.0 - x) / aRow.myOver));
      aLaw.SetValue(i + 1, gp_Pnt2d(x, 2.0 * t * t * (3.0 - 2.0 * t)));
    }
    aRound.SetRadius(aLaw, 1, 1);
    EXPECT_NO_THROW(aRound.Build()) << "over " << aRow.myOver;
    ASSERT_TRUE(aRound.IsDone()) << "over " << aRow.myOver;
    EXPECT_TRUE(BRepCheck_Analyzer(aRound.Shape()).IsValid()) << "over " << aRow.myOver;
    EXPECT_NEAR(Volume(aRound.Shape()) - aBefore, aRow.myAdded, 1.e-4) << "over " << aRow.myOver;
  }
}

// The law of a fillet is read at the point of its elspine: a contour of five edges round two
// cylinders R10 and a box between them cut at 30 deg, its radius 2.5 + 0.4 cos(2 pi (W - W0) / L)
// laid at 33 nodes an edge; at each node the law read at the foot of the spine's point on the
// elspine is the radius laid there within 1e-6 (8.9e-16 measured). Read at the parameter of the
// spine instead, it is off by 2.47e-2: the elspine stands up to 1.4358 off the spine.
TEST(ChFi3d_BuilderTest, ALawOfAFilletIsReadAtThePointOfItsElspine)
{
  const TopoDS_Shape aLeft =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-15.0, 0.0, 0.0), gp::DZ()), 10.0, 60.0).Shape();
  const TopoDS_Shape aRight =
    BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(15.0, 0.0, 0.0), gp::DZ()), 10.0, 60.0).Shape();
  const TopoDS_Shape aMiddle =
    BRepPrimAPI_MakeBox(gp_Pnt(-15.0, -10.0, 0.0), 30.0, 20.0, 60.0).Shape();
  const TopoDS_Shape aBody =
    BRepAlgoAPI_Fuse(BRepAlgoAPI_Fuse(aLeft, aMiddle).Shape(), aRight).Shape();
  const double      aTilt = M_PI / 6.0;
  const gp_Dir      aNormal(-std::sin(aTilt), 0.0, std::cos(aTilt));
  const TopoDS_Face aPlane =
    BRepBuilderAPI_MakeFace(gp_Pln(gp_Pnt(0.0, 0.0, 30.0), aNormal), -100.0, 100.0, -100.0, 100.0)
      .Face();
  const TopoDS_Shape aCut =
    BRepAlgoAPI_Common(aBody, BRepPrimAPI_MakeHalfSpace(aPlane, gp_Pnt(0.0, 0.0, 0.0)).Solid())
      .Shape();
  TopoDS_Edge aLine;
  for (TopExp_Explorer anExp(aCut, TopAbs_EDGE); anExp.More() && aLine.IsNull(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (aCurve.GetType() == GeomAbs_Line
        && std::abs(gp_Vec(gp_Pnt(0.0, 0.0, 30.0), aMid).Dot(gp_Vec(aNormal))) < 1.e-6)
    {
      aLine = TopoDS::Edge(anExp.Current());
    }
  }
  ASSERT_FALSE(aLine.IsNull());
  ChFi3d_FilBuilder aBuilder(aCut);
  aBuilder.Add(2.5, aLine);
  const occ::handle<ChFiDS_FilSpine> aSpine = occ::down_cast<ChFiDS_FilSpine>(aBuilder.Value(1));
  ASSERT_FALSE(aSpine.IsNull());
  const int    aNb = aSpine->NbEdges();
  const double aW0 = aSpine->FirstParameter(1);
  const double aL  = aSpine->LastParameter(aNb) - aW0;
  const auto   aR  = [&](const double theW) {
    return 2.5 + 0.4 * std::cos(2.0 * M_PI * (theW - aW0) / aL);
  };
  for (int j = 1; j <= aNb; ++j)
  {
    const double aFirst = aSpine->FirstParameter(j);
    const double aLast  = aSpine->LastParameter(j);
    for (int i = 0; i < 33; ++i)
    {
      const double aU = i / 32.0;
      aBuilder.SetRadius(gp_XY(aU, aR(aFirst + aU * (aLast - aFirst))), 1, j);
    }
  }
  aBuilder.Compute();
  ASSERT_TRUE(aBuilder.IsDone());
  double aWorst = 0.0;
  for (const occ::handle<ChFiDS_ElSpine>& anElSpine : aSpine->ChangeElSpines())
  {
    const occ::handle<Law_Composite> aLaw = aSpine->Law(anElSpine);
    if (aLaw.IsNull())
    {
      continue;
    }
    for (int j = 1; j <= aNb; ++j)
    {
      const double aFirst = aSpine->FirstParameter(j);
      const double aLast  = aSpine->LastParameter(j);
      for (int i = 0; i < 33; ++i)
      {
        const double                aW = aFirst + i / 32.0 * (aLast - aFirst);
        GeomAPI_ProjectPointOnCurve aFoot(aSpine->Value(aW), anElSpine->BSpline());
        if (aFoot.NbPoints() < 1)
        {
          continue;
        }
        aWorst = std::max(aWorst, std::abs(aLaw->Value(aFoot.LowerDistanceParameter()) - aR(aW)));
      }
    }
  }
  EXPECT_LE(aWorst, 1.e-6);
}

//=================================================================================================

namespace
{
//! a corner of a step of two blocks: under z = 5 a block of 10 x 10 its upright edge at (10, 10)
//! rounded theLower, over it a block of the same print; the edge of the upper block over the
//! rounded one is rounded theUpper
struct StepCorner
{
  double Lower;
  double Upper;
  int    Faces;
  bool   MayRefuse;
};

//! the edge of theShape whose middle is nearest theAt
TopoDS_Edge EdgeNear(const TopoDS_Shape& theShape, const gp_Pnt& theAt)
{
  TopoDS_Edge aBest;
  double      aBestDistance = RealLast();
  for (TopExp_Explorer anEx(theShape, TopAbs_EDGE); anEx.More(); anEx.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEx.Current());
    if (BRep_Tool::Degenerated(anEdge))
    {
      continue;
    }
    const BRepAdaptor_Curve aCurve(anEdge);
    const double            aDistance =
      aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter())).Distance(theAt);
    if (aDistance < aBestDistance)
    {
      aBestDistance = aDistance;
      aBest         = anEdge;
    }
  }
  return aBest;
}

//! the least area of a face of theShape
double LeastFaceArea(const TopoDS_Shape& theShape)
{
  double aLeast = RealLast();
  for (TopExp_Explorer anEx(theShape, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anEx.Current(), aProps);
    aLeast = std::min(aLeast, aProps.Mass());
  }
  return aLeast;
}
} // namespace

// A rounding whose end lands on an arc of an earlier rounding of its own radius eats the face
// between them whole: the step of two blocks of 10, the lower corner rounded R and the upper R on
// top of it, is one rounded corner from the bottom to the top - 12 faces, 1000 - 10 R^2 (1 - pi/4)
// mm^3, no strip of the step left between the two arcs. Of another radius the step stays, 13 faces.
// Reported behaviour: R2 over R2 refused as a face eaten, its radius varied to 0 left a strip of
// 5.9e-9 mm^2, and every rounding of that body afterwards was refused.
TEST(ChFi3d_BuilderTest, ARoundingLandingOnAnArcOfItsRadiusTakesOutTheStripBetweenThem)
{
  const std::vector<StepCorner> aCases = {
    {2.0, 2.0, 12, false},
    {1.0, 1.0, 12, false},
    {0.5, 0.5, 12, false},
    {3.0, 3.0, 12, false},
    {2.0, 1.0, 13, false},
    {3.0, 2.0, 13, false},
    // an upper rounding wider than the lower one needs the top of the lower block the step hid
    {1.0, 2.0, 13, true},
  };
  const double aCorner = 1.0 - M_PI / 4.0;
  for (const StepCorner& aCase : aCases)
  {
    const TopoDS_Shape aLowerBox = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(10, 10, 5)).Shape();
    BRepFilletAPI_MakeFillet aLowerRound(aLowerBox);
    aLowerRound.Add(aCase.Lower, EdgeNear(aLowerBox, gp_Pnt(10, 10, 2.5)));
    aLowerRound.Build();
    ASSERT_TRUE(aLowerRound.IsDone());
    const TopoDS_Shape aStep =
      BRepAlgoAPI_Fuse(aLowerRound.Shape(),
                       BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 5), gp_Pnt(10, 10, 10)).Shape())
        .Shape();
    BRepFilletAPI_MakeFillet aFillet(aStep);
    const TopoDS_Edge        anAsked = EdgeNear(aStep, gp_Pnt(10, 10, 7.5));
    aFillet.Add(aCase.Upper, anAsked);
    aFillet.Build();
    if (!aFillet.IsDone())
    {
      EXPECT_TRUE(aCase.MayRefuse) << "R" << aCase.Upper << " over R" << aCase.Lower << ": refused";
      continue;
    }
    const TopoDS_Shape& aResult = aFillet.Shape();
    const double        anExact =
      1000.0 - 5.0 * aCorner * (aCase.Lower * aCase.Lower + aCase.Upper * aCase.Upper);
    EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid()) << "R" << aCase.Upper << " over R" << aCase.Lower;
    EXPECT_NEAR(Volume(aResult), anExact, 1.e-3) << "R" << aCase.Upper << " over R" << aCase.Lower;
    int aFaces = 0;
    for (TopExp_Explorer anEx(aResult, TopAbs_FACE); anEx.More(); anEx.Next())
    {
      ++aFaces;
    }
    EXPECT_EQ(aFaces, aCase.Faces) << "R" << aCase.Upper << " over R" << aCase.Lower;
    EXPECT_GT(LeastFaceArea(aResult), 1.e-3) << "R" << aCase.Upper << " over R" << aCase.Lower;
    // every face of the step is in the result, deleted, or has its images there; every face of the
    // result is a face of the step, an image of one, or made by the rounding: the face of the lower
    // block whose arc the rounding landed on stands laid again with that arc as its own edge
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aMade;
    TopExp::MapShapes(aResult, TopAbs_FACE, aMade);
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aTold;
    for (TopExp_Explorer anEx(aStep, TopAbs_FACE); anEx.More(); anEx.Next())
    {
      const NCollection_List<TopoDS_Shape> anImages = aFillet.Modified(anEx.Current());
      if (aFillet.IsDeleted(anEx.Current()))
      {
        EXPECT_FALSE(aMade.Contains(anEx.Current())) << "R" << aCase.Upper << " over R" << aCase.Lower;
        continue;
      }
      if (anImages.IsEmpty())
      {
        EXPECT_TRUE(aMade.Contains(anEx.Current()))
          << "R" << aCase.Upper << " over R" << aCase.Lower << ": a face kept is not in the result";
        aTold.Add(anEx.Current());
      }
      for (NCollection_List<TopoDS_Shape>::Iterator anIt(anImages); anIt.More(); anIt.Next())
      {
        EXPECT_TRUE(aMade.Contains(anIt.Value()))
          << "R" << aCase.Upper << " over R" << aCase.Lower << ": an image is not in the result";
        aTold.Add(anIt.Value());
      }
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aFillet.Generated(anAsked)); anIt.More(); anIt.Next())
    {
      aTold.Add(anIt.Value());
    }
    for (int i = 1; i <= aMade.Extent(); ++i)
    {
      EXPECT_TRUE(aTold.Contains(aMade(i)))
        << "R" << aCase.Upper << " over R" << aCase.Lower << ": a face of the result has no history";
    }
  }
}

// A strip of no area a body holds away from the edges asked is the body's, not the rounding's: a
// block of 10 whose top carries a strip between a half circle of R2 and a twin edge on it takes a
// rounding of R1 on a bottom edge, 1000 - 10 (1 - pi/4) mm^3, and of R1 on every bottom edge.
// Reported behaviour: a body left with such a strip refused every rounding asked of it.
TEST(ChFi3d_BuilderTest, AStripOfNoAreaTheBodyHoldsAwayFromTheEdgesAskedDoesNotRefuseTheirRounding)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  TopoDS_Face        aTop;
  for (TopExp_Explorer anEx(aBox, TopAbs_FACE); anEx.More(); anEx.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anEx.Current(), aProps);
    if (std::abs(aProps.CentreOfMass().Z() - 10.0) < 1.e-9)
    {
      aTop = TopoDS::Face(anEx.Current());
    }
  }
  ASSERT_FALSE(aTop.IsNull());
  const occ::handle<Geom_TrimmedCurve> anArc =
    new Geom_TrimmedCurve(new Geom_Circle(gp_Ax2(gp_Pnt(5, 5, 10), gp::DZ()), 2.0), 0.0, M_PI);
  const TopoDS_Edge anExact = BRepBuilderAPI_MakeEdge(anArc).Edge();
  TopoDS_Vertex     aFrom, aTo;
  TopExp::Vertices(anExact, aFrom, aTo);
  const TopoDS_Edge aTwin =
    BRepBuilderAPI_MakeEdge(anArc, aFrom, aTo).Edge();
  BRepBuilderAPI_MakeWire aLoop(anExact);
  aLoop.Add(TopoDS::Edge(aTwin.Reversed()));
  ASSERT_TRUE(aLoop.IsDone());
  const gp_Pln aPlane(gp_Pnt(0, 0, 10), gp::DZ());
  const TopoDS_Face aStrip = BRepBuilderAPI_MakeFace(aPlane, aLoop.Wire()).Face();
  BRepBuilderAPI_MakeFace aHoled(aTop);
  aHoled.Add(TopoDS::Wire(aLoop.Wire().Reversed()));
  TopoDS_Compound aBoth;
  BRep_Builder    aBuilder;
  aBuilder.MakeCompound(aBoth);
  aBuilder.Add(aBoth, aHoled.Face());
  aBuilder.Add(aBoth, aStrip);
  occ::handle<BRepTools_ReShape> aReShape = new BRepTools_ReShape();
  aReShape->Replace(aTop, aBoth);
  const TopoDS_Shape aBody = aReShape->Apply(aBox);
  ASSERT_LE(std::abs(LeastFaceArea(aBody)), 1.e-12) << "the body holds its strip";
  for (const bool isEveryBottomEdge : {false, true})
  {
    BRepFilletAPI_MakeFillet aFillet(aBody);
    int                      anAsked = 0;
    for (TopExp_Explorer anEx(aBody, TopAbs_EDGE); anEx.More(); anEx.Next())
    {
      const BRepAdaptor_Curve aCurve(TopoDS::Edge(anEx.Current()));
      const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
      if (std::abs(aMid.Z()) < 1.e-9 && (isEveryBottomEdge || std::abs(aMid.Y()) < 1.e-9))
      {
        aFillet.Add(1.0, TopoDS::Edge(anEx.Current()));
        ++anAsked;
      }
    }
    aFillet.Build();
    ASSERT_TRUE(aFillet.IsDone()) << anAsked << " bottom edges";
    // the result is as sound as the body it was laid on, the strip kept as it was
    EXPECT_EQ(BRepCheck_Analyzer(aFillet.Shape()).IsValid(), BRepCheck_Analyzer(aBody).IsValid());
    EXPECT_LE(std::abs(LeastFaceArea(aFillet.Shape())), 1.e-12) << "the strip of the body is kept";
    // one edge: its section along its length; four: more than one and less than four of them, the
    // corners where two meet counted once
    const double aSection = 10.0 * (1.0 - M_PI / 4.0);
    const double aVolume  = Volume(aFillet.Shape());
    if (isEveryBottomEdge)
    {
      EXPECT_LT(aVolume, 1000.0 - aSection);
      EXPECT_GT(aVolume, 1000.0 - 4.0 * aSection);
    }
    else
    {
      EXPECT_NEAR(aVolume, 1000.0 - aSection, 1.e-4);
    }
  }
}

// A rounding whose end at a vertex runs on past an edge of the face beyond is built sound or
// refused, never a fault of the program: a gutter whose end face meets the flat side of a swept
// part in an upright edge 5 long, the edge rounded R2 - its end at the top runs over the arc where
// the inner cylinder of the gutter meets the swept face. Its end is refused with its vertex named.
// Reported behaviour: the program fell on this rounding. The body is a sample not distributed:
// read from the folder QYM_BLEND_SAMPLES names (a compound of the body and of the edge), the test
// is passed over without it.
TEST(ChFi3d_BuilderTest, ARoundingRunningPastAnEdgeOfTheFaceBeyondItsEndIsBuiltSoundOrRefused)
{
  const Sample aRead = ReadSample("gutter-end-r2.brp");
  if (!aRead.Missing.empty())
  {
    GTEST_SKIP() << aRead.Missing;
  }
  TopoDS_Iterator    aPart(aRead.Shape);
  const TopoDS_Shape aBody = aPart.Value();
  aPart.Next();
  BRepFilletAPI_MakeFillet aFillet(aBody);
  for (TopoDS_Iterator anEdge(aPart.Value()); anEdge.More(); anEdge.Next())
  {
    aFillet.Add(2.0, TopoDS::Edge(anEdge.Value()));
  }
  ASSERT_EQ(aFillet.NbContours(), 1);
  aFillet.Build();
  if (aFillet.IsDone())
  {
    EXPECT_TRUE(BRepCheck_Analyzer(aFillet.Shape()).IsValid());
  }
  else
  {
    EXPECT_GE(aFillet.NbFaultyContours() + aFillet.NbFaultyVertices(), 1) << "refused with nothing named";
  }
}
