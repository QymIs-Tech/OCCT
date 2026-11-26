// Copyright (c) 2025 OPEN CASCADE SAS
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

#include <vector>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepLProp_SLProps.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepGProp.hxx>
#include <GProp_GProps.hxx>
#include <BRepFilletAPI_MakeChamfer.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRep_Tool.hxx>
#include <gp_Ax2.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <Standard_ConstructionError.hxx>
#include <Standard_Failure.hxx>
#include <StdFail_NotDone.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Vertex.hxx>

#include <gtest/gtest.h>
#include <algorithm>

TEST(BRepFilletAPI_MakeChamferTest, SymmetricChamfer)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeChamfer aChamfer(aBox);
  aChamfer.Add(2.0, anEdge);
  const TopoDS_Shape& aResult = aChamfer.Shape();
  ASSERT_TRUE(aChamfer.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

TEST(BRepFilletAPI_MakeChamferTest, AsymmetricChamfer)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaceMap;
  TopExp::MapShapesAndAncestors(aBox, TopAbs_EDGE, TopAbs_FACE, anEdgeFaceMap);

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
  const TopoDS_Face& aFace  = TopoDS::Face(anEdgeFaceMap.FindFromKey(anEdge).First());

  BRepFilletAPI_MakeChamfer aChamfer(aBox);
  aChamfer.Add(1.0, 3.0, anEdge, aFace);
  const TopoDS_Shape& aResult = aChamfer.Shape();
  ASSERT_TRUE(aChamfer.IsDone());

  BRepCheck_Analyzer anAnalyzer(aResult);
  EXPECT_TRUE(anAnalyzer.IsValid());
}

// Chamfer every edge of a flat 50x50x10 slab with distance 5. The top and
// bottom chamfers of each 50x10 side face (5 + 5) exactly consume the 10 mm
// height, so the intervening side faces must be removed and the opposing
// chamfers must meet cleanly, leaving no degenerate mid edges (issue #1177).
TEST(BRepFilletAPI_MakeChamferTest, Issue1177_ChamferAllEdgesFlatBox_SucceedsWithoutCrash)
{
  BRepPrimAPI_MakeBox aBoxMaker(50.0, 50.0, 10.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  BRepFilletAPI_MakeChamfer aChamfer(aBox);
  for (TopExp_Explorer anExp(aBox, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    aChamfer.Add(5.0, TopoDS::Edge(anExp.Current()));
  }

  ASSERT_NO_THROW(aChamfer.Build()) << "Chamfer build must not crash";

  EXPECT_TRUE(aChamfer.IsDone())
    << "Chamfering all edges of a 50x50x10 slab with d=5 should succeed (issue #1177)";

  if (!aChamfer.IsDone())
  {
    return;
  }

  const TopoDS_Shape& aResult = aChamfer.Shape();
  ASSERT_FALSE(aResult.IsNull());

  BRepCheck_Analyzer anAnalyzer(aResult, true, false, true);
  EXPECT_TRUE(anAnalyzer.IsValid());

  double aMaxTolerance = 0.0;
  for (TopExp_Explorer aVertexExp(aResult, TopAbs_VERTEX); aVertexExp.More(); aVertexExp.Next())
  {
    aMaxTolerance =
      std::max(aMaxTolerance, BRep_Tool::Tolerance(TopoDS::Vertex(aVertexExp.Current())));
  }
  for (TopExp_Explorer anEdgeExp(aResult, TopAbs_EDGE); anEdgeExp.More(); anEdgeExp.Next())
  {
    aMaxTolerance =
      std::max(aMaxTolerance, BRep_Tool::Tolerance(TopoDS::Edge(anEdgeExp.Current())));
  }
  EXPECT_LE(aMaxTolerance, 1.01e-4)
    << "Chamfer construction must not hide inconsistent edge parameterization with tolerance";
}

TEST(BRepFilletAPI_MakeChamferTest, ChamferMoreFaces)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopExp_Explorer anExp(aBox, TopAbs_EDGE);
  ASSERT_TRUE(anExp.More());
  const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());

  BRepFilletAPI_MakeChamfer aChamfer(aBox);
  aChamfer.Add(2.0, anEdge);
  const TopoDS_Shape& aResult = aChamfer.Shape();
  ASSERT_TRUE(aChamfer.IsDone());

  int aFaceCount = 0;
  for (TopExp_Explorer aFaceExp(aResult, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    aFaceCount++;
  }
  EXPECT_GT(aFaceCount, 6);
}

// Regression test for issue #1163: chamfer after boolean fusion must not crash
// due to null shapes in IntersectMoreCorner when topology maps carry stale data.
// Edges at vertices shared by 3+ faces are selected to exercise the complex
// corner-processing paths (IntersectMoreCorner / PerformOneCorner).
TEST(BRepFilletAPI_MakeChamferTest, ChamferAfterBooleanFusion)
{
  BRepPrimAPI_MakeBox aBoxMaker(10.0, 10.0, 10.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  gp_Ax2                   anAxis(gp_Pnt(5.0, 0.0, 5.0), gp_Dir(0.0, 1.0, 0.0));
  BRepPrimAPI_MakeCylinder aCylMaker(anAxis, 3.0, 10.0);
  const TopoDS_Shape&      aCyl = aCylMaker.Shape();
  ASSERT_TRUE(aCylMaker.IsDone());

  BRepAlgoAPI_Fuse aFuse(aBox, aCyl);
  ASSERT_TRUE(aFuse.IsDone());
  const TopoDS_Shape& aFused = aFuse.Shape();

  // Build vertex-to-face count map to identify complex vertices (3+ faces).
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aVtxFaceMap;
  TopExp::MapShapesAndAncestors(aFused, TopAbs_VERTEX, TopAbs_FACE, aVtxFaceMap);

  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    anEdgeFaceMap;
  TopExp::MapShapesAndAncestors(aFused, TopAbs_EDGE, TopAbs_FACE, anEdgeFaceMap);

  // Select edges at vertices with 3+ adjacent faces (complex topology).
  // The box-cylinder fusion geometry above is deterministic and always produces
  // such edges at the intersection seam, so the assertion below is reliable.
  BRepFilletAPI_MakeChamfer aChamfer(aFused);
  int                       anEdgeCount = 0;
  for (TopExp_Explorer anEdgeExp(aFused, TopAbs_EDGE); anEdgeExp.More() && anEdgeCount < 4;
       anEdgeExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeExp.Current());
    if (!anEdgeFaceMap.Contains(anEdge) || anEdgeFaceMap.FindFromKey(anEdge).IsEmpty())
    {
      continue;
    }

    // Check if any vertex of this edge has 3+ faces.
    bool hasComplexVertex = false;
    for (TopExp_Explorer aVtxExp(anEdge, TopAbs_VERTEX); aVtxExp.More(); aVtxExp.Next())
    {
      if (aVtxFaceMap.Contains(aVtxExp.Current())
          && aVtxFaceMap.FindFromKey(aVtxExp.Current()).Size() >= 3)
      {
        hasComplexVertex = true;
        break;
      }
    }
    if (!hasComplexVertex)
    {
      continue;
    }

    const TopoDS_Face& aFace = TopoDS::Face(anEdgeFaceMap.FindFromKey(anEdge).First());
    aChamfer.Add(0.5, 0.5, anEdge, aFace);
    anEdgeCount++;
  }
  ASSERT_GT(anEdgeCount, 0);

  // Must not crash; may succeed or fail gracefully with IsDone() == false.
  try
  {
    aChamfer.Build();
    if (aChamfer.IsDone())
    {
      BRepCheck_Analyzer anAnalyzer(aChamfer.Shape());
      EXPECT_TRUE(anAnalyzer.IsValid());
    }
  }
  catch (const Standard_Failure&)
  {
    // Exception instead of crash is acceptable.
  }
}

// Regression test for issue #1163: sequential chamfers on the same shape
// must not crash due to stale TShape pointers in internal topology maps.
// Each iteration selects a different edge (by index) and verifies the shape
// topology changes, ensuring that successive operations actually modify the
// topology maps that trigger the bug.
TEST(BRepFilletAPI_MakeChamferTest, SequentialChamferNoCrash)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  TopoDS_Shape aShape        = aBox;
  int          aPrevEdges    = 0;
  int          aSuccessCount = 0;

  for (int i = 0; i < 3; ++i)
  {
    // Count edges and pick a different one each iteration.
    NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdgeMap;
    TopExp::MapShapes(aShape, TopAbs_EDGE, anEdgeMap);
    if (anEdgeMap.IsEmpty())
    {
      break;
    }

    // Verify topology actually changed after each successful chamfer.
    if (i > 0 && aPrevEdges > 0)
    {
      EXPECT_NE(anEdgeMap.Extent(), aPrevEdges);
    }
    aPrevEdges = anEdgeMap.Extent();

    // Select edge at different position each iteration to avoid re-chamfering the same edge.
    int                anIdx  = (i * 3 + 1) % anEdgeMap.Extent() + 1;
    const TopoDS_Edge& anEdge = TopoDS::Edge(anEdgeMap(anIdx));

    BRepFilletAPI_MakeChamfer aChamfer(aShape);
    aChamfer.Add(1.0, anEdge);

    try
    {
      aChamfer.Build();
      if (aChamfer.IsDone())
      {
        aShape = aChamfer.Shape();
        aSuccessCount++;
      }
      else
      {
        break;
      }
    }
    catch (const Standard_ConstructionError&)
    {
      // Null-guard from Fix 4 (Arcprolbis) - acceptable graceful failure.
      break;
    }
    catch (const StdFail_NotDone&)
    {
      // Null-guard from Fix 3 (Arcprol) or existing Fv check - acceptable.
      break;
    }
  }
  // Verify at least one chamfer iteration succeeded, ensuring the test
  // meaningfully exercises topology changes rather than trivially passing.
  EXPECT_GE(aSuccessCount, 1);
}

// A block with every edge bevelled by two legs, 1 on the face whose normal runs nearest along Z (then Y, then X) and 2
// on the other, as the bevels of a body are laid: at each corner the two other bevels, cut through the points where one
// of the three meets them, end at one point for one choice of that bevel, and the corner is the flat triangle of the
// three points where the bevels meet in pairs. Taken at another bevel, the corner had four points 0.44 off one plane,
// a filled patch, and no offset of the body was built on it (-0.5, the offset of a wall of 0.5 inward).
TEST(BRepFilletAPI_MakeChamferTest, EveryCornerOfBevelsOfTwoLegsIsAFlatTriangleAndTheBodyOffsets)
{
  const TopoDS_Shape aBox = BRepPrimAPI_MakeBox(20.0, 20.0, 20.0).Shape();
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher> anEdgeFaces;
  TopExp::MapShapesAndAncestors(aBox, TopAbs_EDGE, TopAbs_FACE, anEdgeFaces);
  // the face whose normal runs nearest along Z, then Y, then X takes the first leg
  const auto aRank = [](const TopoDS_Face& theFace) {
    const gp_Dir aNormal = BRepAdaptor_Surface(theFace).Plane().Axis().Direction();
    return std::abs(aNormal.Z()) * 4.0 + std::abs(aNormal.Y()) * 2.0 + std::abs(aNormal.X());
  };
  BRepFilletAPI_MakeChamfer aChamfer(aBox);
  for (int anIndex = 1; anIndex <= anEdgeFaces.Extent(); ++anIndex)
  {
    const TopoDS_Edge&                     anEdge  = TopoDS::Edge(anEdgeFaces.FindKey(anIndex));
    const NCollection_List<TopoDS_Shape>& aFaces  = anEdgeFaces.FindFromIndex(anIndex);
    const TopoDS_Face&                     aFirst  = TopoDS::Face(aFaces.First());
    const TopoDS_Face&                     aSecond = TopoDS::Face(aFaces.Last());
    aChamfer.Add(1.0, 2.0, anEdge, aRank(aFirst) > aRank(aSecond) ? aFirst : aSecond);
  }
  aChamfer.Build();
  ASSERT_TRUE(aChamfer.IsDone());
  const TopoDS_Shape aBevelled = aChamfer.Shape();
  ASSERT_TRUE(BRepCheck_Analyzer(aBevelled).IsValid());
  int aCurved = 0;
  for (TopExp_Explorer anExp(aBevelled, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).GetType() != GeomAbs_Plane)
    {
      ++aCurved;
    }
  }
  EXPECT_EQ(aCurved, 0) << "a corner of the bevels stands on a patch, not a plane";
  BRepOffset_MakeOffset anOffset;
  anOffset.Initialize(aBevelled, -0.5, 1.0e-3, BRepOffset_Skin, false, false, GeomAbs_Intersection);
  anOffset.MakeOffsetShape();
  EXPECT_TRUE(anOffset.IsDone()) << "the body bevelled is not offset by -0.5";
}

namespace
{
//! The largest angle, deg, between the normals of theFace and of a face it meets that is no plane
//! along a body's axis
//! - a bevel - across their common edges, read at 50 stations on each.
double LargestTurnToTheBevels(const TopoDS_Shape& theBody, const TopoDS_Face& theFace)
{
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aFacesOf;
  TopExp::MapShapesAndAncestors(theBody, TopAbs_EDGE, TopAbs_FACE, aFacesOf);
  const auto aNormal =
    [](const TopoDS_Edge& theEdge, const TopoDS_Face& theOn, const double theT, gp_Dir& theN) {
      double                          aF = 0.0, aL = 0.0;
      const occ::handle<Geom2d_Curve> aPC = BRep_Tool::CurveOnSurface(theEdge, theOn, aF, aL);
      if (aPC.IsNull())
      {
        return false;
      }
      const gp_Pnt2d      aUV = aPC->Value(theT);
      BRepAdaptor_Surface aSurface(theOn);
      BRepLProp_SLProps   aProps(aSurface, aUV.X(), aUV.Y(), 1, 1.e-7);
      if (!aProps.IsNormalDefined())
      {
        return false;
      }
      theN = aProps.Normal();
      if (theOn.Orientation() == TopAbs_REVERSED)
      {
        theN.Reverse();
      }
      return true;
    };
  double aLargest = 0.0;
  for (TopExp_Explorer anExp(theFace, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    TopoDS_Face        anOther;
    for (const TopoDS_Shape& aFace : aFacesOf.FindFromKey(anEdge))
    {
      if (!aFace.IsSame(theFace))
      {
        anOther = TopoDS::Face(aFace);
      }
    }
    if (anOther.IsNull())
    {
      continue;
    }
    BRepAdaptor_Surface anOtherSurface(anOther);
    if (anOtherSurface.GetType() == GeomAbs_Plane)
    {
      const gp_Dir aN = anOtherSurface.Plane().Axis().Direction();
      if (std::abs(aN.X()) > 0.9999 || std::abs(aN.Y()) > 0.9999 || std::abs(aN.Z()) > 0.9999)
      {
        continue;
      }
    }
    double aFirst = 0.0, aLast = 0.0;
    BRep_Tool::Range(anEdge, aFirst, aLast);
    for (int k = 0; k < 50; ++k)
    {
      const double aT = aFirst + (aLast - aFirst) * (k + 0.5) / 50.0;
      gp_Dir       aN1, aN2;
      if (aNormal(anEdge, theFace, aT, aN1) && aNormal(anEdge, anOther, aT, aN2))
      {
        aLargest = std::max(aLargest, aN1.Angle(aN2) * 180.0 / M_PI);
      }
    }
  }
  return aLargest;
}
} // namespace

// The patch of a corner of three bevels set back meets each bevel tangentially: approximated in 200
// pieces of degree 14 held by the G1 criterion over the bevels' borders. A block's corner,
// legs 1.5, set back 2.5: within 0.1 deg (0.12 in 30 pieces of degree 8 under the G0 criterion);
// the corner of an L, legs 2, set back 2.5 to 6: within 0.5 deg (up to 4.79 so). Every body sound.
TEST(BRepFilletAPI_MakeChamferTest, ThePatchOfACornerOfBevelsSetBackMeetsEachBevelTangentially)
{
  struct Corner
  {
    TopoDS_Shape myBody;
    double       myLeg;
    double       mySetback;
    double       myWithin;
  };

  const TopoDS_Shape aBlock = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  const TopoDS_Shape anL =
    BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(20.0, 20.0, 10.0).Shape(),
                    BRepPrimAPI_MakeBox(gp_Pnt(10, 10, -1), gp_Pnt(21, 21, 11)).Shape())
      .Shape();
  std::vector<Corner> aCorners = {{aBlock, 1.5, 2.5, 0.1}};
  for (const double aSetback : {2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0})
  {
    aCorners.push_back({anL, 2.0, aSetback, 0.5});
  }
  const gp_Pnt aVertex(10.0, 10.0, 10.0);
  for (const Corner& aCorner : aCorners)
  {
    BRepFilletAPI_MakeChamfer aChamfer(aCorner.myBody);
    for (TopExp_Explorer anExp(aCorner.myBody, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
      if (BRep_Tool::Pnt(TopExp::FirstVertex(anEdge)).Distance(aVertex) < 1.e-7
          || BRep_Tool::Pnt(TopExp::LastVertex(anEdge)).Distance(aVertex) < 1.e-7)
      {
        aChamfer.Add(aCorner.myLeg, anEdge);
      }
    }
    aChamfer.SetCornerSetback(aCorner.mySetback);
    aChamfer.Build();
    ASSERT_TRUE(aChamfer.IsDone()) << "set back " << aCorner.mySetback;
    EXPECT_TRUE(BRepCheck_Analyzer(aChamfer.Shape()).IsValid()) << "set back " << aCorner.mySetback;
    int aPatches = 0;
    for (TopExp_Explorer anExp(aChamfer.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const TopoDS_Face& aFace = TopoDS::Face(anExp.Current());
      if (BRepAdaptor_Surface(aFace).GetType() == GeomAbs_Plane)
      {
        continue;
      }
      ++aPatches;
      EXPECT_LE(LargestTurnToTheBevels(aChamfer.Shape(), aFace), aCorner.myWithin)
        << "set back " << aCorner.mySetback << ", legs " << aCorner.myLeg;
    }
    EXPECT_EQ(aPatches, 1) << "set back " << aCorner.mySetback;
  }
}

// A bevel the walk calls done with no face made is not done: every edge of a cube of 10 bevelled
// 5.001 or 6 is refused; at 4.9 the faces hold it and it is built, the cube less its eight corners.
TEST(BRepFilletAPI_MakeChamferTest,
     EveryEdgeOfACubeBevelledPastHalfItsSideIsRefusedNotTheCubeAsItWas)
{
  const TopoDS_Shape aCube = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape();
  for (const double aLeg : {4.9, 5.001, 6.0})
  {
    BRepFilletAPI_MakeChamfer aChamfer(aCube);
    for (TopExp_Explorer anExp(aCube, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      aChamfer.Add(aLeg, TopoDS::Edge(anExp.Current()));
    }
    aChamfer.Build();
    if (aLeg < 5.0)
    {
      ASSERT_TRUE(aChamfer.IsDone()) << "leg " << aLeg;
      EXPECT_TRUE(BRepCheck_Analyzer(aChamfer.Shape()).IsValid()) << "leg " << aLeg;
      GProp_GProps aProps;
      BRepGProp::VolumeProperties(aChamfer.Shape(), aProps);
      EXPECT_LT(aProps.Mass(), 1000.0) << "leg " << aLeg;
    }
    else
    {
      EXPECT_FALSE(aChamfer.IsDone()) << "leg " << aLeg << ": the cube came back as it was";
    }
  }
}
