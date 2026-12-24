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

#include <BRep_Tool.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <BRepClass3d_SolidClassifier.hxx>
#include <gp.hxx>
#include <gp_Ax1.hxx>
#include <gp_Ax2.hxx>
#include <gp_Circ.hxx>
#include <gp_Dir.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Trsf.hxx>
#include <gp_Vec.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <TopoDS_Compound.hxx>
#include <BRep_Builder.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepBuilderAPI_MakeEdge.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeWire.hxx>
#include <BRepBuilderAPI_Transform.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <GC_MakeArcOfCircle.hxx>
#include <Message_ProgressIndicator.hxx>
#include <Message_ProgressScope.hxx>
#include <GeomAPI_Interpolate.hxx>
#include <Geom_BSplineCurve.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_HArray1.hxx>
#include <NCollection_IndexedMap.hxx>
#include <NCollection_List.hxx>
#include <NCollection_Map.hxx>
#include <Poly_Triangulation.hxx>
#include <Precision.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>

#include <cmath>
#include <vector>

#include <gtest/gtest.h>

TEST(BRepOffsetAPI_MakeThickSolidTest, HollowBox)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  // Get the first face to remove.
  TopExp_Explorer anExp(aBox, TopAbs_FACE);
  ASSERT_TRUE(anExp.More());
  TopoDS_Face aFaceToRemove = TopoDS::Face(anExp.Current());

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  aFacesToRemove.Append(aFaceToRemove);

  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aBox, aFacesToRemove, -1.0, Precision::Confusion());
  aMaker.Build();

  ASSERT_TRUE(aMaker.IsDone());

  const TopoDS_Shape& aResult = aMaker.Shape();
  EXPECT_FALSE(aResult.IsNull());

  BRepCheck_Analyzer aChecker(aResult);
  EXPECT_TRUE(aChecker.IsValid());
}

TEST(BRepOffsetAPI_MakeThickSolidTest, HollowBoxVolume)
{
  BRepPrimAPI_MakeBox aBoxMaker(20.0, 20.0, 20.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  GProp_GProps aOrigProps;
  BRepGProp::VolumeProperties(aBox, aOrigProps);
  const double anOrigVolume = aOrigProps.Mass();

  TopExp_Explorer anExp(aBox, TopAbs_FACE);
  ASSERT_TRUE(anExp.More());
  TopoDS_Face aFaceToRemove = TopoDS::Face(anExp.Current());

  NCollection_List<TopoDS_Shape> aFacesToRemove;
  aFacesToRemove.Append(aFaceToRemove);

  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aBox, aFacesToRemove, -1.0, Precision::Confusion());
  aMaker.Build();

  ASSERT_TRUE(aMaker.IsDone());

  const TopoDS_Shape& aResult = aMaker.Shape();
  ASSERT_FALSE(aResult.IsNull());

  GProp_GProps aHollowProps;
  BRepGProp::VolumeProperties(aResult, aHollowProps);
  const double aHollowVolume = aHollowProps.Mass();

  // Hollowed box must have less volume than the original solid.
  EXPECT_LT(aHollowVolume, anOrigVolume);
}

TEST(BRepOffsetAPI_MakeThickSolidTest, MakeThickSolidBySimple)
{
  BRepPrimAPI_MakeBox aBoxMaker(10.0, 10.0, 10.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  // Extract a single face (non-closed shell) for MakeThickSolidBySimple.
  TopExp_Explorer anExp(aBox, TopAbs_FACE);
  ASSERT_TRUE(anExp.More());
  TopoDS_Face aFace = TopoDS::Face(anExp.Current());

  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidBySimple(aFace, 2.0);
  aMaker.Build();

  ASSERT_TRUE(aMaker.IsDone());

  const TopoDS_Shape& aResult = aMaker.Shape();
  EXPECT_FALSE(aResult.IsNull());

  BRepCheck_Analyzer aChecker(aResult);
  EXPECT_TRUE(aChecker.IsValid());
}

TEST(BRepOffsetAPI_MakeThickSolidTest, ThickSolidLargerVolume)
{
  BRepPrimAPI_MakeBox aBoxMaker(10.0, 10.0, 10.0);
  const TopoDS_Shape& aBox = aBoxMaker.Shape();
  ASSERT_TRUE(aBoxMaker.IsDone());

  // Extract a single face for MakeThickSolidBySimple.
  TopExp_Explorer anExp(aBox, TopAbs_FACE);
  ASSERT_TRUE(anExp.More());
  TopoDS_Face aFace = TopoDS::Face(anExp.Current());

  // Compute the area of the original face to estimate expected volume.
  GProp_GProps aFaceProps;
  BRepGProp::SurfaceProperties(aFace, aFaceProps);
  const double aFaceArea = aFaceProps.Mass();

  const double                 anOffset = 2.0;
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidBySimple(aFace, anOffset);
  aMaker.Build();

  ASSERT_TRUE(aMaker.IsDone());

  const TopoDS_Shape& aResult = aMaker.Shape();
  ASSERT_FALSE(aResult.IsNull());

  GProp_GProps aResultProps;
  BRepGProp::VolumeProperties(aResult, aResultProps);
  const double aResultVolume = std::abs(aResultProps.Mass());

  // The thickened face should produce a solid with volume > 0.
  // A planar face of area A thickened by offset d produces volume approximately A*d.
  EXPECT_GT(aResultVolume, aFaceArea * anOffset * 0.5);
}

// A rim of a shell eaten across its width keeps the rest of it whole: a box of 50 shelled 2 inward,
// open at its top and bottom, the two top edges of its front wall rounded R1 - the front of the
// rim, 2 wide, eaten by the two roundings meeting in its middle - lands the frame less the
// roundings along the outer edge of 50 and the inner of 46, 19200 - (1 - pi / 4) 96 mm^3, and its
// rim the U of 384 - 96 mm^2.
TEST(BRepOffsetAPI_MakeThickSolidTest, RimOfAShellEatenAcrossItsWidthLeavesTheRestWhole)
{
  const TopoDS_Shape             aBox = BRepPrimAPI_MakeBox(50.0, 50.0, 50.0).Shape();
  NCollection_List<TopoDS_Shape> anOpen;
  for (TopExp_Explorer anExp(aBox, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    const double aZ = aProps.CentreOfMass().Z();
    if (std::abs(aZ) < 1.e-9 || std::abs(aZ - 50.0) < 1.e-9)
    {
      anOpen.Append(anExp.Current());
    }
  }
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aBox, anOpen, -2.0, Precision::Confusion(), BRepOffset_Skin, true);
  ASSERT_TRUE(aMaker.IsDone());
  const TopoDS_Shape       aFrame = aMaker.Shape();
  BRepFilletAPI_MakeFillet aFillet(aFrame);
  for (TopExp_Explorer anExp(aFrame, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const TopoDS_Edge& anEdge = TopoDS::Edge(anExp.Current());
    BRepAdaptor_Curve  aCurve(anEdge);
    const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (std::abs(aMid.Z() - 50.0) < 1.e-9 && std::abs(aMid.X() - 25.0) < 1.e-9
        && (std::abs(aMid.Y()) < 1.e-9 || std::abs(aMid.Y() - 2.0) < 1.e-9)
        && aFillet.Contour(anEdge) == 0)
    {
      aFillet.Add(1.0, anEdge);
    }
  }
  ASSERT_EQ(aFillet.NbContours(), 2);
  aFillet.Build();
  ASSERT_TRUE(aFillet.IsDone());
  const TopoDS_Shape& aResult = aFillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(aResult).IsValid());
  double aRim  = 0.0;
  int    aRims = 0;
  for (TopExp_Explorer aFaceExp(aResult, TopAbs_FACE); aFaceExp.More(); aFaceExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(aFaceExp.Current(), aProps);
    BRepAdaptor_Surface aSurf(TopoDS::Face(aFaceExp.Current()), false);
    if (aSurf.GetType() == GeomAbs_Plane && std::abs(aProps.CentreOfMass().Z() - 50.0) < 1.e-9)
    {
      aRim += aProps.Mass();
      ++aRims;
      // the rim is one face of one wire, not a ring of two wires along the line the roundings met on:
      // its triangles cover its own area (288 mm^2), where a ring is covered across the roundings (333)
      int aWires = 0;
      for (TopExp_Explorer aWireExp(aFaceExp.Current(), TopAbs_WIRE); aWireExp.More(); aWireExp.Next())
      {
        ++aWires;
      }
      EXPECT_EQ(aWires, 1) << "the rim a ring of wires";
      const TopoDS_Shape aMeshed = BRepBuilderAPI_Copy(aFaceExp.Current()).Shape();
      BRepMesh_IncrementalMesh(aMeshed, 0.1, false, 0.3, false).Perform();
      TopLoc_Location                         aLoc;
      const occ::handle<Poly_Triangulation> aTri = BRep_Tool::Triangulation(TopoDS::Face(aMeshed), aLoc);
      ASSERT_FALSE(aTri.IsNull()) << "the rim not covered";
      double aCovered = 0.0;
      for (int t = 1; t <= aTri->NbTriangles(); ++t)
      {
        int n1 = 0;
        int n2 = 0;
        int n3 = 0;
        aTri->Triangle(t).Get(n1, n2, n3);
        const gp_Pnt p1 = aTri->Node(n1).Transformed(aLoc.Transformation());
        const gp_Pnt p2 = aTri->Node(n2).Transformed(aLoc.Transformation());
        const gp_Pnt p3 = aTri->Node(n3).Transformed(aLoc.Transformation());
        aCovered += 0.5 * gp_Vec(p1, p2).Crossed(gp_Vec(p1, p3)).Magnitude();
      }
      EXPECT_NEAR(aCovered, aProps.Mass(), 0.05 * aProps.Mass()) << "the rim covered wrong";
    }
  }
  EXPECT_EQ(aRims, 1);
  EXPECT_NEAR(aRim, 288.0, 1.e-6);
  GProp_GProps aVolume;
  BRepGProp::VolumeProperties(aResult, aVolume);
  EXPECT_NEAR(aVolume.Mass(), 19200.0 - (1.0 - M_PI / 4.0) * (50.0 + 46.0), 1.e-4);
}

// Two blocks apart, shelled as one shape, each opened at its top and walled 1 inward: the shape in
// two parts is no refusal - two solids come out, each the block less its cavity 8 x 8 x 9, together
// 2 (1000 - 576) = 848.
TEST(BRepOffsetAPI_MakeThickSolidTest, PartsApartShelledAsOneComeOutASolidEach)
{
  BRep_Builder    aBuilder;
  TopoDS_Compound aParts;
  aBuilder.MakeCompound(aParts);
  NCollection_List<TopoDS_Shape> anOpen;
  for (const double anX : {0.0, 30.0})
  {
    const TopoDS_Shape aBlock = BRepPrimAPI_MakeBox(gp_Pnt(anX, 0.0, 0.0), 10.0, 10.0, 10.0).Shape();
    aBuilder.Add(aParts, aBlock);
    for (TopExp_Explorer anExp(aBlock, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      GProp_GProps aProps;
      BRepGProp::SurfaceProperties(anExp.Current(), aProps);
      if (std::abs(aProps.CentreOfMass().Z() - 10.0) < 1.e-9)
      {
        anOpen.Append(anExp.Current());
      }
    }
  }
  ASSERT_EQ(anOpen.Extent(), 2);
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aParts, anOpen, -1.0, 1.e-3, BRepOffset_Skin, false, false, GeomAbs_Intersection);
  aMaker.Build();
  ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
  int aSolids = 0;
  for (TopExp_Explorer anExp(aMaker.Shape(), TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    ++aSolids;
  }
  EXPECT_EQ(aSolids, 2);
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(aMaker.Shape(), aProps);
  EXPECT_NEAR(aProps.Mass(), 848.0, 1.e-6);
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
}

// A cap meeting the part along concave edges is unwound from its own side: a block of 20 with a
// pocket 10 x 10 x 5 in its top, the bottom of the pocket opened and the walls grown 1 outward by
// arcs, comes out done and sound, a wall 1 thick along the side of the pocket (at x = 5.5) and
// nothing over its opened bottom (at z = 15.5); the side of the sign of the offset alone would unwind
// that cap against the pocket.
TEST(BRepOffsetAPI_MakeThickSolidTest, ACapAtTheBottomOfAPocketIsOpenedFromItsOwnSide)
{
  const TopoDS_Shape aBlock  = BRepPrimAPI_MakeBox(20.0, 20.0, 20.0).Shape();
  const TopoDS_Shape aPocket = BRepPrimAPI_MakeBox(gp_Pnt(5.0, 5.0, 15.0), 10.0, 10.0, 5.0).Shape();
  BRepAlgoAPI_Cut    aCut(aBlock, aPocket);
  ASSERT_TRUE(aCut.IsDone());
  NCollection_List<TopoDS_Shape> anOpen;
  for (TopExp_Explorer anExp(aCut.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
  {
    GProp_GProps aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    if (std::abs(aProps.CentreOfMass().Z() - 15.0) < 1.e-9)
    {
      anOpen.Append(anExp.Current());
    }
  }
  ASSERT_EQ(anOpen.Extent(), 1);
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aCut.Shape(), anOpen, 1.0, 1.e-3, BRepOffset_Skin, false, false, GeomAbs_Arc);
  aMaker.Build();
  ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
  // the wall grown 1 into the pocket stands along its side; over its opened bottom nothing stands
  BRepClass3d_SolidClassifier aBesideWall(aMaker.Shape(), gp_Pnt(5.5, 10.0, 17.0), 1.e-7);
  EXPECT_EQ(aBesideWall.State(), TopAbs_IN) << "no wall grown along the side of the pocket";
  BRepClass3d_SolidClassifier aOverBottom(aMaker.Shape(), gp_Pnt(10.0, 10.0, 15.5), 1.e-7);
  EXPECT_EQ(aOverBottom.State(), TopAbs_OUT) << "the bottom of the pocket closed by the wall";
}

//! A box between two corners.
static TopoDS_Shape BoxOf(const double theX1,
                          const double theY1,
                          const double theZ1,
                          const double theX2,
                          const double theY2,
                          const double theZ2)
{
  return BRepPrimAPI_MakeBox(gp_Pnt(theX1, theY1, theZ1), gp_Pnt(theX2, theY2, theZ2)).Shape();
}

//! An upright post from its foot.
static TopoDS_Shape PostOf(const double theX,
                           const double theY,
                           const double theZ,
                           const double theRadius,
                           const double theHeight)
{
  const gp_Ax2 anAxis(gp_Pnt(theX, theY, theZ), gp::DZ());
  return BRepPrimAPI_MakeCylinder(anAxis, theRadius, theHeight).Shape();
}

//! The two shapes as one, the faces and the edges on one surface or line made whole.
static TopoDS_Shape Fused(const TopoDS_Shape& theFirst, const TopoDS_Shape& theSecond)
{
  BRepAlgoAPI_Fuse aFuse(theFirst, theSecond);
  EXPECT_TRUE(aFuse.IsDone());
  ShapeUpgrade_UnifySameDomain aUnify(aFuse.Shape(), true, true, false);
  aUnify.Build();
  return aUnify.Shape();
}

static double VolumeOf(const TopoDS_Shape& theShape)
{
  GProp_GProps aProps;
  BRepGProp::VolumeProperties(theShape, aProps, 1.e-7);
  return aProps.Mass();
}

static int NbSolids(const TopoDS_Shape& theShape)
{
  int aNb = 0;
  for (TopExp_Explorer anExp(theShape, TopAbs_SOLID); anExp.More(); anExp.Next())
  {
    ++aNb;
  }
  return aNb;
}

//! The faces of the shape lying on the horizontal planes at the heights given.
static NCollection_List<TopoDS_Shape> PlanesAt(const TopoDS_Shape&        theShape,
                                               const std::vector<double>& theHeights)
{
  NCollection_List<TopoDS_Shape> aFaces;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
    if (aSurface.GetType() != GeomAbs_Plane
        || std::abs(aSurface.Plane().Axis().Direction().Z()) < 1.0 - 1.e-9)
    {
      continue;
    }
    for (const double aHeight : theHeights)
    {
      if (std::abs(aSurface.Plane().Location().Z() - aHeight) < 1.e-7)
      {
        aFaces.Append(anExp.Current());
      }
    }
  }
  return aFaces;
}

//! A plate 60 x 40 x 10 with bosses R8, 20 high, on two corners and the middle of its back edge,
//! their feet rounded R1, and its top, the face to hold open.
struct PlateWithRoundedFeet
{
  TopoDS_Shape Body;
  TopoDS_Face  Top;
};

static PlateWithRoundedFeet PlateWithRoundedBossFeet()
{
  TopoDS_Shape aBody = BRepPrimAPI_MakeBox(60.0, 40.0, 10.0).Shape();
  for (const gp_Pnt& aCorner :
       {gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(60.0, 0.0, 0.0), gp_Pnt(30.0, 40.0, 0.0)})
  {
    const TopoDS_Shape aBoss =
      BRepPrimAPI_MakeCylinder(gp_Ax2(aCorner, gp::DZ()), 8.0, 20.0).Shape();
    BRepAlgoAPI_Fuse aFuse(aBody, aBoss);
    EXPECT_TRUE(aFuse.IsDone());
    aBody = aFuse.Shape();
  }
  // the feet: the arcs on the top of the plate
  BRepFilletAPI_MakeFillet aFeet(aBody);
  for (TopExp_Explorer anExp(aBody, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt      aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    if (aCurve.GetType() == GeomAbs_Circle && std::abs(aMid.Z() - 10.0) < 1.e-7)
    {
      aFeet.Add(1.0, TopoDS::Edge(anExp.Current()));
    }
  }
  EXPECT_EQ(aFeet.NbContours(), 3);
  aFeet.Build();
  EXPECT_TRUE(aFeet.IsDone());
  NCollection_List<TopoDS_Shape> anOpen;
  for (TopExp_Explorer anExp(aFeet.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
  {
    BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
    GProp_GProps        aProps;
    BRepGProp::SurfaceProperties(anExp.Current(), aProps);
    if (aSurface.GetType() == GeomAbs_Plane && std::abs(aProps.CentreOfMass().Z() - 10.0) < 1.e-7)
    {
      anOpen.Append(anExp.Current());
    }
  }
  EXPECT_EQ(anOpen.Extent(), 1) << "the faces of the top of the plate";
  return PlateWithRoundedFeet{aFeet.Shape(),
                              anOpen.IsEmpty() ? TopoDS_Face() : TopoDS::Face(anOpen.First())};
}

// A cap with the plate under it and the bosses over it: the bosses R8 standing on a plate
// 60 x 40 x 10, their feet rounded R1, opened at the top of the plate and walled 2 inward. The
// plate is hollowed under the opening and the bosses up to 2 under their tops, the wall of a foot
// keeps its thickness 2 up to the opening and ends there upright: the wall comes out sound, one
// solid, of the volume counted by the distance to the faces that stay (13015.0 by points 0.2
// apart).
TEST(BRepOffsetAPI_MakeThickSolidTest,
     AWallInwardBesideAFaceHeldOpenOffsetsTheEdgesBetweenThemByItsSize)
{
  const PlateWithRoundedFeet aPlate = PlateWithRoundedBossFeet();
  ASSERT_FALSE(aPlate.Top.IsNull());
  ASSERT_TRUE(BRepCheck_Analyzer(aPlate.Body).IsValid()) << "the plate is broken before the wall";
  NCollection_List<TopoDS_Shape> anOpen;
  anOpen.Append(aPlate.Top);
  BRepOffsetAPI_MakeThickSolid aMaker;
  ASSERT_NO_THROW({
    aMaker.MakeThickSolidByJoin(aPlate.Body, anOpen, -2.0, 1.e-3);
    aMaker.Build();
  });
  ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
  EXPECT_EQ(NbSolids(aMaker.Shape()), 1);
  EXPECT_NEAR(VolumeOf(aPlate.Body), 34064.185, 0.01);
  EXPECT_NEAR(VolumeOf(aMaker.Shape()), 13014.815, 0.01);

  // and with the faces and the edges of the plate made whole
  ShapeUpgrade_UnifySameDomain aUnify(aPlate.Body, true, true, false);
  aUnify.Build();
  BRepOffsetAPI_MakeThickSolid aWhole;
  aWhole.MakeThickSolidByJoin(aUnify.Shape(), PlanesAt(aUnify.Shape(), {10.0}), -2.0, 1.e-3);
  ASSERT_TRUE(aWhole.IsDone()) << "error " << aWhole.MakeOffset().Error();
  EXPECT_TRUE(BRepCheck_Analyzer(aWhole.Shape()).IsValid());
  EXPECT_NEAR(VolumeOf(aWhole.Shape()), 13014.815, 0.01);
}

// The caps the body goes down from along some edges and up from along others, held against the
// cavity made by itself: the volume of the wall is that of the body less that of its cavity (or,
// for a wall growing outward, of the grown body less the body), and a solid stands for every piece
// the opening parts the wall into. Both joins make the same wall where no corner of it is rounded.
TEST(BRepOffsetAPI_MakeThickSolidTest, ACapWithTheBodyOnBothSidesOfItIsWalledAsTheBodyLessItsCavity)
{
  const TopoDS_Shape aPlate         = BoxOf(0, 0, 0, 60, 40, 10);
  const TopoDS_Shape aBoss          = Fused(aPlate, PostOf(30, 20, 0, 8, 20));
  const TopoDS_Shape aCavityOfPlate = BoxOf(2, 2, 2, 58, 38, 10);
  const TopoDS_Shape aTwoBosses =
    Fused(Fused(aPlate, PostOf(15, 20, 0, 6, 20)), PostOf(42, 20, 0, 8, 18));
  const TopoDS_Shape aBoxBoss = Fused(aPlate, BoxOf(20, 12, 0, 40, 28, 20));
  const TopoDS_Shape aThrough = Fused(aPlate, PostOf(30, 20, -10, 8, 30));
  const TopoDS_Shape aRing    = Fused(PostOf(0, 0, 0, 20, 10), PostOf(0, 0, 0, 8, 20));

  struct Case
  {
    const char*         Name;
    TopoDS_Shape        Body;
    std::vector<double> OpenZ; //!< the heights of the opened horizontal planes
    TopoDS_Shape        Cavity;
    int                 NbSolids;
  };

  const std::vector<Case> aCases = {
    {"a boss", aBoss, {10.0}, Fused(aCavityOfPlate, PostOf(30, 20, 2, 6, 16)), 2},
    {"two bosses",
     aTwoBosses,
     {10.0},
     Fused(Fused(aCavityOfPlate, PostOf(15, 20, 2, 4, 16)), PostOf(42, 20, 2, 6, 14)),
     3},
    {"a boss of a box", aBoxBoss, {10.0}, Fused(aCavityOfPlate, BoxOf(22, 14, 2, 38, 26, 18)), 2},
    {"a boss, its top open",
     aBoss,
     {10.0, 20.0},
     Fused(aCavityOfPlate, PostOf(30, 20, 2, 6, 18)),
     2},
    {"a boss, the bottom open",
     aBoss,
     {0.0, 10.0},
     Fused(BoxOf(2, 2, 0, 58, 38, 10), PostOf(30, 20, 0, 6, 18)),
     2},
    {"a boss on both sides",
     aThrough,
     {0.0, 10.0},
     Fused(BoxOf(2, 2, 0, 58, 38, 10), PostOf(30, 20, -8, 6, 26)),
     3},
    {"a round plate", aRing, {10.0}, Fused(PostOf(0, 0, 2, 18, 8), PostOf(0, 0, 2, 6, 16)), 2}};
  for (const Case& aCase : aCases)
  {
    ASSERT_TRUE(BRepCheck_Analyzer(aCase.Body).IsValid()) << aCase.Name;
    for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
    {
      SCOPED_TRACE(testing::Message() << aCase.Name << ", join " << static_cast<int>(aJoin));
      BRepOffsetAPI_MakeThickSolid aMaker;
      aMaker.MakeThickSolidByJoin(aCase.Body,
                                  PlanesAt(aCase.Body, aCase.OpenZ),
                                  -2.0,
                                  1.e-3,
                                  BRepOffset_Skin,
                                  false,
                                  false,
                                  aJoin);
      ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
      EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
      EXPECT_EQ(NbSolids(aMaker.Shape()), aCase.NbSolids);
      EXPECT_NEAR(VolumeOf(aMaker.Shape()), VolumeOf(aCase.Body) - VolumeOf(aCase.Cavity), 1.e-3);
    }
  }
}

// The wall of a plate with a boss growing 2 outward, the top of the plate open: round the plate a
// box 2 larger up to the opening, round the boss a post 2 larger from the opening on.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallOutwardOfAPlateWithABossStandsRoundBoth)
{
  const TopoDS_Shape           aBody = Fused(BoxOf(0, 0, 0, 60, 40, 10), PostOf(30, 20, 0, 8, 20));
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aBody,
                              PlanesAt(aBody, {10.0}),
                              2.0,
                              1.e-3,
                              BRepOffset_Skin,
                              false,
                              false,
                              GeomAbs_Intersection);
  ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
  EXPECT_EQ(NbSolids(aMaker.Shape()), 2);
  const double aGrown = 64.0 * 44.0 * 12.0 + M_PI * 100.0 * 12.0;
  EXPECT_NEAR(VolumeOf(aMaker.Shape()), aGrown - VolumeOf(aBody), 1.e-3);
}

// A cap round a boss, curved: a post R20 with a boss R5 on its side, opened at the side of the post
// and walled 2 inward, the boss on the seam of the post or across from it.
TEST(BRepOffsetAPI_MakeThickSolidTest, ACurvedCapRoundABossOnItIsWalledWhereverItsSeamStands)
{
  for (const double aSide : {1.0, -1.0})
  {
    SCOPED_TRACE(aSide);
    const gp_Ax2       anAxis(gp_Pnt(0.0, 0.0, 20.0), gp_Dir(aSide, 0.0, 0.0));
    const TopoDS_Shape aBody =
      Fused(PostOf(0, 0, 0, 20, 40), BRepPrimAPI_MakeCylinder(anAxis, 5.0, 30.0).Shape());
    const TopoDS_Shape aCavity =
      Fused(PostOf(0, 0, 2, 20, 36), BRepPrimAPI_MakeCylinder(anAxis, 3.0, 28.0).Shape());
    NCollection_List<TopoDS_Shape> anOpen;
    for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
    {
      const BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
      if (aSurface.GetType() == GeomAbs_Cylinder && aSurface.Cylinder().Radius() > 19.0)
      {
        anOpen.Append(anExp.Current());
      }
    }
    BRepOffsetAPI_MakeThickSolid aMaker;
    aMaker.MakeThickSolidByJoin(aBody, anOpen, -2.0, 1.e-3);
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    EXPECT_EQ(NbSolids(aMaker.Shape()), 3);
    EXPECT_NEAR(VolumeOf(aMaker.Shape()), VolumeOf(aBody) - VolumeOf(aCavity), 1.e-3);
  }
}

//! A profile in the plane XZ drawn 40 along Y.
static TopoDS_Shape DrawnProfile(const std::vector<TopoDS_Edge>& theEdges)
{
  BRepBuilderAPI_MakeWire aWire;
  for (const TopoDS_Edge& anEdge : theEdges)
  {
    aWire.Add(anEdge);
  }
  TopoDS_Shape aBody =
    BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(aWire.Wire()).Face(), gp_Vec(0, 40, 0)).Shape();
  if (VolumeOf(aBody) < 0.0)
  {
    aBody.Reverse();
  }
  return aBody;
}

static TopoDS_Edge LineXZ(const double theX1,
                          const double theZ1,
                          const double theX2,
                          const double theZ2)
{
  return BRepBuilderAPI_MakeEdge(gp_Pnt(theX1, 0, theZ1), gp_Pnt(theX2, 0, theZ2)).Edge();
}

//! The arc of a circle about a centre from one angle over a sweep, in degrees.
static TopoDS_Edge ArcXZ(const double theX,
                         const double theZ,
                         const double theRadius,
                         const double theFrom,
                         const double theSweep)
{
  const auto aPointAt = [&](const double theTurn) {
    const double anAngle = theTurn * M_PI / 180.0;
    return gp_Pnt(theX + theRadius * std::cos(anAngle), 0.0, theZ + theRadius * std::sin(anAngle));
  };
  return BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(aPointAt(theFrom),
                                                    aPointAt(theFrom + 0.5 * theSweep),
                                                    aPointAt(theFrom + theSweep))
                                   .Value())
    .Edge();
}

//! The shape with its round edges at the height 10 rounded R1.
static TopoDS_Shape WithRoundedFoot(const TopoDS_Shape& theSharp)
{
  BRepFilletAPI_MakeFillet aFoot(theSharp);
  for (TopExp_Explorer anExp(theSharp, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    if (aCurve.GetType() == GeomAbs_Circle
        && std::abs(aCurve.Circle().Location().Z() - 10.0) < 1.e-7
        && aFoot.Contour(TopoDS::Edge(anExp.Current())) == 0)
    {
      aFoot.Add(1.0, TopoDS::Edge(anExp.Current()));
    }
  }
  aFoot.Build();
  EXPECT_TRUE(aFoot.IsDone());
  return aFoot.Shape();
}

//! A plate 60 x 40 x 10 with a boss R8, 20 high, at theX over its middle, the foot rounded R1.
static TopoDS_Shape PlateWithRoundedBoss(const double theX)
{
  return WithRoundedFoot(Fused(BoxOf(0, 0, 0, 60, 40, 10), PostOf(theX, 20, 0, 8, 20)));
}

// A wall curving up from the cap tangent to it keeps its thickness up to the cap. A floor at 10 for
// 40, a quarter of R20 up from it to 30 and a step of 10 behind it, the floor opened and the walls
// 1 inward: the offset R21 of the arc runs on under the floor up to it, or, where the kernel does
// not find that wall of the whole body (the profile drawn the other way, joined by arcs), the wall
// ends upright at the edge of the floor. The volume is that of the profile of the cavity, from 1
// over the bottom to R21 about the axis of the arc and 1 under the top.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallCurvingUpTangentToTheCapKeepsItsThicknessUpToIt)
{
  // the area under the circle x^2 + z^2 = 21^2 from 0 to x
  const auto anUnder = [](const double theX) {
    return 0.5 * (theX * std::sqrt(441.0 - theX * theX) + 441.0 * std::asin(theX / 21.0));
  };
  const double aRun     = std::sqrt(440.0);
  const double aFar     = std::sqrt(41.0);
  const double aLip     = anUnder(aFar) - 20.0 * aFar;
  const double anUpward = 39.0 * 9.0 + 29.0 * aRun - anUnder(aRun) + (29.0 - aRun) * 28.0;

  const std::vector<TopoDS_Edge> aProfile       = {LineXZ(0, 0, 0, 10),
                                                   LineXZ(0, 10, 40, 10),
                                                   ArcXZ(40, 30, 20, 270, 90),
                                                   LineXZ(60, 30, 70, 30),
                                                   LineXZ(70, 30, 70, 0),
                                                   LineXZ(70, 0, 0, 0)};
  const std::vector<TopoDS_Edge> aTurnedProfile = {LineXZ(0, 0, 70, 0),
                                                   LineXZ(70, 0, 70, 30),
                                                   LineXZ(70, 30, 60, 30),
                                                   ArcXZ(40, 30, 20, 0, -90),
                                                   LineXZ(40, 10, 0, 10),
                                                   LineXZ(0, 10, 0, 0)};
  for (const bool isTurned : {false, true})
  {
    const TopoDS_Shape aBody = DrawnProfile(isTurned ? aTurnedProfile : aProfile);
    ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
    for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
    {
      SCOPED_TRACE(testing::Message()
                   << "turned " << isTurned << ", join " << static_cast<int>(aJoin));
      BRepOffsetAPI_MakeThickSolid aMaker;
      aMaker.MakeThickSolidByJoin(aBody,
                                  PlanesAt(aBody, {10.0}),
                                  -1.0,
                                  1.e-3,
                                  BRepOffset_Skin,
                                  false,
                                  false,
                                  aJoin);
      ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
      EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
      const bool   isUpright = isTurned && aJoin == GeomAbs_Arc;
      const double aCavity   = 38.0 * (isUpright ? anUpward : anUpward - aLip);
      EXPECT_NEAR(VolumeOf(aMaker.Shape()), VolumeOf(aBody) - aCavity, 1.e-3);
      // right beside the edge of the floor the wall is 1 deep
      BRepClass3d_SolidClassifier aBeside(aMaker.Shape());
      aBeside.Perform(gp_Pnt(40.05, 20.0, 9.05), 1.e-7);
      EXPECT_EQ(aBeside.State(), TopAbs_IN) << "the wall is shaved at the floor";
      aBeside.Perform(gp_Pnt(40.05, 20.0, 8.95), 1.e-7);
      EXPECT_EQ(aBeside.State(), TopAbs_OUT) << "the wall is thicker than asked for";
    }
  }
}

// A boss 1 from the side of the plate to its rounded foot, walled 2: the wall of the side would
// reach under the foot, past the cut the plate and the boss are walled apart by, and be lost there.
// The answer is a refusal, not a wall with a hollow in it.
TEST(BRepOffsetAPI_MakeThickSolidTest, AFootNearerToTheSideThanTheWallIsRefusedAndNotThinned)
{
  const TopoDS_Shape           aBody = PlateWithRoundedBoss(50.0);
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aBody, PlanesAt(aBody, {10.0}), -2.0, 1.e-3);
  EXPECT_FALSE(aMaker.IsDone());
  EXPECT_EQ(aMaker.MakeOffset().Error(), BRepOffset_MixedConnectivity);
}

// A channel with its floor at 10 between two walls 10 thick, rounded R5 to the floor on both sides,
// the floor opened and the walls 1 inward: under each rounding the wall is 1 thick up to the edge
// of the floor, R6 about its axis, and ends there upright.
TEST(BRepOffsetAPI_MakeThickSolidTest,
     AFloorBetweenTwoRoundedWallsIsOpenedAndTheWallsKeepTheirThickness)
{
  const TopoDS_Shape aBody = DrawnProfile({LineXZ(0, 0, 60, 0),
                                           LineXZ(60, 0, 60, 40),
                                           LineXZ(60, 40, 50, 40),
                                           LineXZ(50, 40, 50, 15),
                                           ArcXZ(45, 15, 5, 270, 90),
                                           LineXZ(45, 10, 15, 10),
                                           ArcXZ(15, 15, 5, 180, 90),
                                           LineXZ(10, 15, 10, 40),
                                           LineXZ(10, 40, 0, 40),
                                           LineXZ(0, 40, 0, 0)});
  ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
  const double aCavity = 38.0 * (30.0 * 9.0 + 2.0 * (8.0 * 38.0 + 6.0 * 14.0 - 9.0 * M_PI));
  for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
  {
    SCOPED_TRACE(static_cast<int>(aJoin));
    BRepOffsetAPI_MakeThickSolid aMaker;
    aMaker.MakeThickSolidByJoin(aBody,
                                PlanesAt(aBody, {10.0}),
                                -1.0,
                                1.e-3,
                                BRepOffset_Skin,
                                false,
                                false,
                                aJoin);
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    EXPECT_NEAR(VolumeOf(aMaker.Shape()), VolumeOf(aBody) - aCavity, 1.e-3);
  }
}

// A boss in the middle of the plate, its foot rounded R1: the wall 2 thick runs on along the foot,
// R3 about its axis, down to 8 at the edge of the opening, where it ends upright. In both joins the
// volume is that of the body less its cavity, turned of the profile between the post and the foot.
TEST(BRepOffsetAPI_MakeThickSolidTest, TheWallOfARoundedFootKeepsItsThicknessUpToTheOpening)
{
  const TopoDS_Shape aBody = PlateWithRoundedBoss(30.0);
  for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
  {
    SCOPED_TRACE(static_cast<int>(aJoin));
    BRepOffsetAPI_MakeThickSolid aMaker;
    aMaker.MakeThickSolidByJoin(aBody,
                                PlanesAt(aBody, {10.0}),
                                -2.0,
                                1.e-3,
                                BRepOffset_Skin,
                                false,
                                false,
                                aJoin);
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    EXPECT_EQ(NbSolids(aMaker.Shape()), 2);
    // the ring from 6 to 9 under the foot: 9 high less a quarter of a disc R3 about (9, 11)
    const double aQuarter = 0.25 * M_PI * 9.0;
    const double aMoment  = 9.0 * aQuarter - 9.0; // about the axis of the boss: 9 A - R^3 / 3
    const double aRing    = 2.0 * M_PI * (9.0 * (81.0 - 36.0) / 2.0 - aMoment);
    const double aCavity  = 56.0 * 36.0 * 8.0 - M_PI * 81.0 * 8.0 + M_PI * 36.0 * 16.0 + aRing;
    EXPECT_NEAR(VolumeOf(aMaker.Shape()), VolumeOf(aBody) - aCavity, 1.e-3);
  }
}

// The history of a wall made with the body on both sides of its cap: every face of the body but the
// cap still stands and has a face offset from it, the cap became the rims of the wall, and all of
// them are faces of the wall. No edge of the body is told gone while it stands in the wall.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallOfACapWithTheBodyOnBothSidesTellsWhatItsFacesCameFrom)
{
  const TopoDS_Shape aBody = Fused(BoxOf(0, 0, 0, 60, 40, 10), PostOf(30, 20, 0, 8, 20));
  const NCollection_List<TopoDS_Shape> anOpen = PlanesAt(aBody, {10.0});
  ASSERT_EQ(anOpen.Extent(), 1);
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aBody, anOpen, -2.0, 1.e-3);
  ASSERT_TRUE(aMaker.IsDone());
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher> aOfWall;
  for (TopExp_Explorer anExp(aMaker.Shape(), TopAbs_FACE); anExp.More(); anExp.Next())
  {
    aOfWall.Add(anExp.Current());
  }
  for (TopExp_Explorer anExp(aBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const TopoDS_Shape&                  aFace = anExp.Current();
    const bool                           isCap = aFace.IsSame(anOpen.First());
    const NCollection_List<TopoDS_Shape> aKept = aMaker.Modified(aFace);
    const NCollection_List<TopoDS_Shape> aMade = aMaker.Generated(aFace);
    if (isCap)
    {
      EXPECT_EQ(aKept.Extent(), 2) << "the rim of the plate and that of the boss";
    }
    else
    {
      EXPECT_FALSE(aMaker.IsDeleted(aFace));
      EXPECT_TRUE(!aKept.IsEmpty() || aOfWall.Contains(aFace)) << "a face of the body is lost";
      EXPECT_FALSE(aMade.IsEmpty()) << "a face of the body with no face offset from it";
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aKept); anIt.More(); anIt.Next())
    {
      EXPECT_TRUE(aOfWall.Contains(anIt.Value())) << "a face told of is no face of the wall";
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aMade); anIt.More(); anIt.Next())
    {
      EXPECT_TRUE(aOfWall.Contains(anIt.Value())) << "a face told of is no face of the wall";
    }
  }

  const auto aMiddleOf = [](const TopoDS_Shape& theEdge) {
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(theEdge));
    return aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
  };
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges, anEdgesOfWall;
  TopExp::MapShapes(aBody, TopAbs_EDGE, anEdges);
  TopExp::MapShapes(aMaker.Shape(), TopAbs_EDGE, anEdgesOfWall);
  int aNbStanding = 0;
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    const gp_Pnt aMiddle = aMiddleOf(anEdges(i));
    int          aStands = 0;
    for (int j = 1; j <= anEdgesOfWall.Extent() && aStands == 0; ++j)
    {
      aStands = aMiddleOf(anEdgesOfWall(j)).Distance(aMiddle) < 1.e-6 ? j : 0;
    }
    if (aStands == 0)
    {
      continue;
    }
    ++aNbStanding;
    SCOPED_TRACE(testing::Message()
                 << "the edge at " << aMiddle.X() << ", " << aMiddle.Y() << ", " << aMiddle.Z());
    EXPECT_FALSE(aMaker.IsDeleted(anEdges(i))) << "told gone, it stands";
    bool                                 isTold = anEdgesOfWall(aStands).IsSame(anEdges(i));
    const NCollection_List<TopoDS_Shape> aKept  = aMaker.Modified(anEdges(i));
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aKept); anIt.More(); anIt.Next())
    {
      EXPECT_TRUE(anEdgesOfWall.Contains(anIt.Value())) << "an edge told of is not of the wall";
      isTold = isTold || anIt.Value().IsSame(anEdgesOfWall(aStands));
    }
    EXPECT_TRUE(isTold) << "the edge of the wall it became is not told";
  }
  EXPECT_EQ(aNbStanding, anEdges.Extent()) << "every edge of the body stands in its wall";
}

// Bosses on a corner of the plate and on its edge meet its sides along concave upright edges,
// wherever the seam of the boss stands. Joined by arcs the cavity is rounded R2 about each of the
// two edges; met by intersection the offset of the round face runs on past its edge to the offset
// of the plane - 19.47 deg for the boss on the edge, 10.8 % of the gap of its half turn - and the
// cavity is the body of the offsets.
TEST(BRepOffsetAPI_MakeThickSolidTest, ABossOnTheSideOfThePlateIsWalledByArcsAndByIntersection)
{
  for (const gp_Pnt& aFoot : {gp_Pnt(0.0, 0.0, 0.0), gp_Pnt(30.0, 40.0, 0.0)})
  {
    const TopoDS_Shape aCavity =
      Fused(BoxOf(2, 2, 2, 58, 38, 10), PostOf(aFoot.X(), aFoot.Y(), 2, 6, 16));
    for (int aTurn = 0; aTurn < 360; aTurn += 45)
    {
      const double       anAngle = aTurn * M_PI / 180.0;
      const gp_Ax2       anAxis(aFoot, gp::DZ(), gp_Dir(std::cos(anAngle), std::sin(anAngle), 0.0));
      const TopoDS_Shape aBody =
        Fused(BoxOf(0, 0, 0, 60, 40, 10), BRepPrimAPI_MakeCylinder(anAxis, 8.0, 20.0).Shape());
      for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
      {
        for (const bool isFull : {false, true})
        {
          SCOPED_TRACE(testing::Message()
                       << "the boss at " << aFoot.X() << ", " << aFoot.Y() << ", the seam at "
                       << aTurn << ", join " << static_cast<int>(aJoin) << ", full " << isFull);
          BRepOffsetAPI_MakeThickSolid aMaker;
          aMaker.MakeThickSolidByJoin(aBody,
                                      PlanesAt(aBody, {10.0}),
                                      -2.0,
                                      1.e-3,
                                      BRepOffset_Skin,
                                      isFull,
                                      false,
                                      aJoin);
          ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
          EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
          EXPECT_EQ(NbSolids(aMaker.Shape()), 1);
          // by arcs the cavity grows by the two corners between y = 2, r = 6 and R2 about (8, 0), 8
          // high
          const double aCorners = aJoin == GeomAbs_Arc ? 17.3518 : 0.0;
          EXPECT_NEAR(VolumeOf(aMaker.Shape()),
                      VolumeOf(aBody) - VolumeOf(aCavity) - aCorners,
                      1.e-3);
        }
      }
    }
  }
}

// The body itself is no wall: a plate with a box beside it, their faces on one plane left in two
// where the boxes met, opened at its top and walled 2 inward by intersection. The offset faces of
// the sides split so do not close; with none of them standing the answer is a refusal that says so,
// not the body closed over its caps again.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallWithNoFaceOffsetIsRefusedAndNotTheBodyAsItWas)
{
  BRepAlgoAPI_Fuse aFuse(BoxOf(0, 0, 0, 60, 40, 10), BoxOf(20, 30, 0, 40, 50, 10));
  ASSERT_TRUE(aFuse.IsDone());
  BRepOffsetAPI_MakeThickSolid aMaker;
  aMaker.MakeThickSolidByJoin(aFuse.Shape(),
                              PlanesAt(aFuse.Shape(), {10.0}),
                              -2.0,
                              1.e-3,
                              BRepOffset_Skin,
                              false,
                              false,
                              GeomAbs_Intersection);
  EXPECT_FALSE(aMaker.IsDone());
  EXPECT_EQ(aMaker.MakeOffset().Error(), BRepOffset_NoOffsetFaces);
}

// The plate with rounded boss feet offset as a wall offsets it - intersected, in the
// full mode on curved faces, its opened top held at its place - answers without an exception and
// without a crash: an edge of no vertex among its offset edges has a list of no pave block of its
// own, not the pool at -1 the pave filler would read, and a common edge of no trimmed edge known
// is its own untrimmed edge.
TEST(BRepOffsetAPI_MakeThickSolidTest,
     AnOffsetOfAPlateWithRoundedBossFeetHeldOpenAtItsTopAnswersWithoutACrash)
{
  const PlateWithRoundedFeet aPlate = PlateWithRoundedBossFeet();
  ASSERT_FALSE(aPlate.Top.IsNull());
  BRepOffset_MakeOffset anOffset;
  anOffset.Initialize(aPlate.Body, -2.0, 1.e-3, BRepOffset_Skin, true, false, GeomAbs_Intersection);
  anOffset.SetCompleteOnCurved(true);
  anOffset.SetOffsetOnFace(aPlate.Top, 0.0);
  ASSERT_NO_THROW(anOffset.MakeOffsetShape());
  if (anOffset.IsDone() && !anOffset.Shape().IsNull())
  {
    EXPECT_TRUE(BRepCheck_Analyzer(anOffset.Shape()).IsValid());
  }
}

//! The cylindrical faces of the shape of the radius given.
static NCollection_List<TopoDS_Shape> RoundsOf(const TopoDS_Shape& theShape, const double theRadius)
{
  NCollection_List<TopoDS_Shape> aFaces;
  for (TopExp_Explorer anExp(theShape, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const BRepAdaptor_Surface aSurface(TopoDS::Face(anExp.Current()));
    if (aSurface.GetType() == GeomAbs_Cylinder
        && std::abs(aSurface.Cylinder().Radius() - theRadius) < 1.e-7)
    {
      aFaces.Append(anExp.Current());
    }
  }
  return aFaces;
}

//! A plate 60 x 40 x 10 with the edges whose middles pass the test rounded.
static TopoDS_Shape RoundedPlate(const double theRadius, bool (*theIsRounded)(const gp_Pnt&))
{
  const TopoDS_Shape                                            aPlate = BoxOf(0, 0, 0, 60, 40, 10);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anEdges;
  TopExp::MapShapes(aPlate, TopAbs_EDGE, anEdges);
  BRepFilletAPI_MakeFillet aRound(aPlate);
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(anEdges(i)));
    if (theIsRounded(aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()))))
    {
      aRound.Add(theRadius, TopoDS::Edge(anEdges(i)));
    }
  }
  aRound.Build();
  EXPECT_TRUE(aRound.IsDone());
  return aRound.Shape();
}

// A round face opened, the walls beside it going off tangent to it: the fillet of an edge and the
// round ends of a slotted bar. The cap is no plane, its walls are measured by its normal at each
// place of its edges, and they stand to their thickness: a wall ends where its offset meets the
// surface of the cap. The bar is a stadium 40 between centres, R10, 40 wide: to each of the four
// strips of its flats belongs the piece of the disc over 10 - t from the axis.
TEST(BRepOffsetAPI_MakeThickSolidTest, AnOpenedFilletAndTheRoundEndsOfABarLeaveTheWallsBesideThem)
{
  const auto         isUpright     = [](const gp_Pnt& theMiddle) { return theMiddle.Z() == 5.0; };
  const TopoDS_Shape aFilleted     = RoundedPlate(4.0, [](const gp_Pnt& theMiddle) {
    return std::abs(theMiddle.Z() - 10.0) < 1.e-7 && std::abs(theMiddle.Y()) < 1.e-7;
  });
  const TopoDS_Shape aCornered     = RoundedPlate(5.0, isUpright);
  const TopoDS_Shape aBar          = DrawnProfile({LineXZ(0, 0, 40, 0),
                                                   ArcXZ(40, 10, 10, 270, 180),
                                                   LineXZ(40, 20, 0, 20),
                                                   ArcXZ(0, 10, 10, 90, 180)});
  const auto         aWallOfTheBar = [](const double theT) {
    const double aLow = 10.0 - theT;
    const double aRun = std::sqrt(100.0 - aLow * aLow);
    const double aLip = 0.5 * (aRun * aLow + 100.0 * std::asin(aRun / 10.0)) - aLow * aRun;
    return 2.0 * theT * (800.0 + 100.0 * M_PI) + (40.0 - 2.0 * theT) * (80.0 * theT + 4.0 * aLip);
  };
  NCollection_List<TopoDS_Shape> aOneCorner;
  aOneCorner.Append(RoundsOf(aCornered, 5.0).First());

  struct Case
  {
    const char*                    Name;
    TopoDS_Shape                   Body;
    NCollection_List<TopoDS_Shape> Open;
    int                            NbOpen;
    double                         Offset;
    double                         Volume;
  };

  const std::vector<Case> aCases = {
    {"the fillet of an edge", aFilleted, RoundsOf(aFilleted, 4.0), 1, -1.0, 6165.469},
    {"four rounded corners", aCornered, RoundsOf(aCornered, 5.0), 4, -1.0, 6167.881},
    {"one corner of four", aCornered, aOneCorner, 1, -1.0, 6239.426},
    {"the ends of a bar", aBar, RoundsOf(aBar, 10.0), 2, -1.0, aWallOfTheBar(1.0)},
    {"the ends of a bar", aBar, RoundsOf(aBar, 10.0), 2, -2.0, aWallOfTheBar(2.0)}};
  for (const Case& aCase : aCases)
  {
    ASSERT_EQ(aCase.Open.Extent(), aCase.NbOpen) << aCase.Name;
    for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
    {
      SCOPED_TRACE(testing::Message() << aCase.Name << ", offset " << aCase.Offset << ", join "
                                      << static_cast<int>(aJoin));
      BRepOffsetAPI_MakeThickSolid aMaker;
      aMaker.MakeThickSolidByJoin(aCase.Body,
                                  aCase.Open,
                                  aCase.Offset,
                                  1.e-3,
                                  BRepOffset_Skin,
                                  false,
                                  false,
                                  aJoin);
      ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
      EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
      EXPECT_NEAR(VolumeOf(aMaker.Shape()), aCase.Volume, 1.e-3);
    }
  }
}

//! Asks for a stop at the first step of the scope named, and counts the steps shown there.
class StopInScope : public Message_ProgressIndicator
{
public:
  explicit StopInScope(const char* theName)
      : myName(theName)
  {
  }

  int NbSteps() const { return myNbSteps; }

protected:
  bool UserBreak() override { return myNbSteps > 0; }

  void Show(const Message_ProgressScope& theScope, const bool) override
  {
    if (theScope.Name() != nullptr && myName == theScope.Name())
    {
      ++myNbSteps;
    }
  }

private:
  TCollection_AsciiString myName;
  int                     myNbSteps = 0;
};

// The walls beside the edges tangent to a cap are measured after they are built. A stop asked for
// at the first place measured is heard at the next one, and the answer is a stop.
TEST(BRepOffsetAPI_MakeThickSolidTest, AStopIsHeardWhileTheWallsAreMeasuredBesideTheCap)
{
  const TopoDS_Shape                   aBody  = RoundedPlate(4.0, [](const gp_Pnt& theMiddle) {
    return std::abs(theMiddle.Z() - 10.0) < 1.e-7 && std::abs(theMiddle.Y()) < 1.e-7;
  });
  const NCollection_List<TopoDS_Shape> anOpen = RoundsOf(aBody, 4.0);
  const occ::handle<StopInScope> aStop = new StopInScope("Measuring the walls beside the caps");
  BRepOffsetAPI_MakeThickSolid   aMaker;
  aMaker.MakeThickSolidByJoin(aBody,
                              anOpen,
                              -1.0,
                              1.e-3,
                              BRepOffset_Skin,
                              false,
                              false,
                              GeomAbs_Arc,
                              false,
                              aStop->Start());
  EXPECT_FALSE(aMaker.IsDone());
  EXPECT_EQ(aMaker.MakeOffset().Error(), BRepOffset_UserBreak);
  EXPECT_GE(aStop->NbSteps(), 1) << "the walls were not measured under the progress";
  EXPECT_LE(aStop->NbSteps(), 3) << "the measuring went on after the stop";
}

// A plate with a boss, its foot rounded, walled outward from its top: the wall under the plate and
// round it and the wall over the foot and the boss are two solids, none turned inside out. The
// volumes are those of the walls of revolution over the foot and of the box less the plate, the
// walls meeting sharp. A foot no wider than the wall has no offset face and is refused.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallOutwardOfARoundedFootIsTwoWallsOfTheirVolume)
{
  struct Row
  {
    double Foot;
    double Wall;
    double Volume;
  };

  const TopoDS_Shape aSharp      = Fused(BoxOf(0, 0, 0, 60, 40, 10), PostOf(30, 20, 0, 8, 20));
  constexpr double   THE_REFUSED = 0.0;
  for (const Row& aRow : {Row{2.0, 1.0, 5459.1089},
                          Row{3.0, 1.5, 8472.9897},
                          Row{1.0, 1.0, THE_REFUSED},
                          Row{1.0, 1.5, THE_REFUSED}})
  {
    SCOPED_TRACE(testing::Message() << "the foot R" << aRow.Foot << ", the wall " << aRow.Wall);
    BRepFilletAPI_MakeFillet aFoot(aSharp);
    for (TopExp_Explorer anExp(aSharp, TopAbs_EDGE); anExp.More(); anExp.Next())
    {
      const BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
      if (aCurve.GetType() == GeomAbs_Circle
          && std::abs(aCurve.Circle().Location().Z() - 10.0) < 1.e-7)
      {
        aFoot.Add(aRow.Foot, TopoDS::Edge(anExp.Current()));
        break;
      }
    }
    aFoot.Build();
    ASSERT_TRUE(aFoot.IsDone());
    const TopoDS_Shape           aBody = aFoot.Shape();
    BRepOffsetAPI_MakeThickSolid aMaker;
    aMaker.MakeThickSolidByJoin(aBody,
                                PlanesAt(aBody, {10.0}),
                                aRow.Wall,
                                1.e-3,
                                BRepOffset_Skin,
                                false,
                                false,
                                GeomAbs_Intersection);
    if (aRow.Volume == THE_REFUSED)
    {
      EXPECT_FALSE(aMaker.IsDone());
      EXPECT_NE(aMaker.MakeOffset().Error(), BRepOffset_NoError);
      continue;
    }
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    EXPECT_EQ(NbSolids(aMaker.Shape()), 2);
    for (TopExp_Explorer anExp(aMaker.Shape(), TopAbs_SOLID); anExp.More(); anExp.Next())
    {
      EXPECT_GT(VolumeOf(anExp.Current()), 0.0);
    }
    EXPECT_NEAR(VolumeOf(aMaker.Shape()), aRow.Volume, 0.01);
  }
}

// The top of a plate 60 x 40 x 10 left in two faces, one of them opened: the other runs on flat
// from the cap, and the wall over it ends upright at the line they share.
TEST(BRepOffsetAPI_MakeThickSolidTest, ATopOfTwoFacesWithOneOpenedIsWalledUnderTheOther)
{
  BRepAlgoAPI_Fuse aFuse(BoxOf(0, 0, 0, 30, 40, 10), BoxOf(30, 0, 0, 60, 40, 10));
  ASSERT_TRUE(aFuse.IsDone());
  const TopoDS_Shape                   aBody = aFuse.Shape();
  const NCollection_List<TopoDS_Shape> aTops = PlanesAt(aBody, {10.0});
  ASSERT_EQ(aTops.Extent(), 2);
  NCollection_List<TopoDS_Shape> anOpen;
  anOpen.Append(aTops.First());
  // outward: the box grown by 1 less the plate less the 1 over the opened half (31 x 42); inward:
  // the plate less the cavity 58 x 38 x 8 less the 1 over it under the opened half (29 x 38)
  for (const double aWall : {1.0, -1.0})
  {
    SCOPED_TRACE(aWall);
    const double                 aWanted = aWall > 0.0 ? 62.0 * 42.0 * 12.0 - 24000.0 - 31.0 * 42.0
                                                       : 24000.0 - 58.0 * 38.0 * 8.0 - 29.0 * 38.0;
    BRepOffsetAPI_MakeThickSolid aMaker;
    aMaker.MakeThickSolidByJoin(aBody,
                                anOpen,
                                aWall,
                                1.e-3,
                                BRepOffset_Skin,
                                false,
                                false,
                                GeomAbs_Intersection);
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    EXPECT_NEAR(VolumeOf(aMaker.Shape()), aWanted, 1.e-3);
  }
}

// A block with no face opened, walled past its middle: the offset planes have passed one another
// and leave no cavity. Laid as a cavity the shell turned over came as a wall of 4, sound and of 992
// mm^3, where 6 was asked; a block turned off the axes came as done with no shape at all.
TEST(BRepOffsetAPI_MakeThickSolidTest, AClosedBlockWalledPastItsMiddleIsRefused)
{
  struct Row
  {
    gp_Pnt size;
    double turn;
  };

  const Row THE_ROWS[] = {{gp_Pnt(10, 10, 10), 0.0},
                          {gp_Pnt(10, 10, 10), 0.7},
                          {gp_Pnt(30, 20, 10), 0.0},
                          {gp_Pnt(30, 20, 10), 0.7}};
  for (const Row& aRow : THE_ROWS)
  {
    gp_Trsf aTurn;
    aTurn.SetRotation(gp_Ax1(gp::Origin(), gp_Dir(1, 2, 3)), aRow.turn);
    const TopoDS_Shape aBlock =
      BRepBuilderAPI_Transform(BoxOf(0, 0, 0, aRow.size.X(), aRow.size.Y(), aRow.size.Z()),
                               aTurn,
                               true)
        .Shape();
    for (const GeomAbs_JoinType aJoin : {GeomAbs_Arc, GeomAbs_Intersection})
    {
      for (const double aWall : {-4.0, -4.9, -5.0, -5.1, -6.0, -9.0, -12.0})
      {
        SCOPED_TRACE(testing::Message()
                     << "the block of " << aRow.size.X() << " turned " << aRow.turn << ", the wall "
                     << aWall << ", join " << static_cast<int>(aJoin));
        BRepOffsetAPI_MakeThickSolid aMaker;
        aMaker.MakeThickSolidByJoin(aBlock,
                                    NCollection_List<TopoDS_Shape>(),
                                    aWall,
                                    1.e-3,
                                    BRepOffset_Skin,
                                    false,
                                    false,
                                    aJoin);
        if (aWall <= -5.0)
        {
          EXPECT_FALSE(aMaker.IsDone());
          EXPECT_NE(aMaker.MakeOffset().Error(), BRepOffset_NoError);
          continue;
        }
        ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
        const double aCavity = (aRow.size.X() + 2.0 * aWall) * (aRow.size.Y() + 2.0 * aWall)
                               * (aRow.size.Z() + 2.0 * aWall);
        EXPECT_NEAR(VolumeOf(aMaker.Shape()),
                    aRow.size.X() * aRow.size.Y() * aRow.size.Z() - aCavity,
                    1.e-6);
      }
    }
  }
}

// A sheet thickened to either side is a sound solid the right side out.
TEST(BRepOffsetAPI_MakeThickSolidTest, ASheetThickenedToEitherSideIsASolid)
{
  const TopoDS_Shape aSheet = BRepBuilderAPI_MakeFace(gp_Pln(), 0.0, 20.0, 0.0, 10.0).Shape();
  for (const double aThickness : {1.0, -1.0})
  {
    SCOPED_TRACE(testing::Message() << "the thickness " << aThickness);
    BRepOffset_MakeOffset aMaker;
    aMaker.Initialize(aSheet,
                      aThickness,
                      1.e-3,
                      BRepOffset_Skin,
                      false,
                      false,
                      GeomAbs_Intersection,
                      true);
    aMaker.MakeThickSolid();
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
    EXPECT_NEAR(VolumeOf(aMaker.Shape()), 200.0, 1.e-6);
  }
}

// A sound wall is told by the side its material lies on, not by the sign of its volume: the fixed
// rule of the volume errs on a wall of a long spline. A ring drawn by 690 poles of a wavy outline,
// opened at its top and walled 0.2 inward and outward, is built.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallOfALongSplineIsBuilt)
{
  constexpr int                            THE_POINTS = 690;
  occ::handle<NCollection_HArray1<gp_Pnt>> aPoints = new NCollection_HArray1<gp_Pnt>(1, THE_POINTS);
  for (int i = 1; i <= THE_POINTS; ++i)
  {
    const double anAngle = 2.0 * M_PI * (i - 1) / THE_POINTS;
    const double aRadius = 60.0 + std::sin(12.0 * anAngle);
    aPoints->SetValue(i, gp_Pnt(aRadius * std::cos(anAngle), aRadius * std::sin(anAngle), 0.0));
  }
  GeomAPI_Interpolate anOutline(aPoints, true, 1.e-7);
  anOutline.Perform();
  ASSERT_TRUE(anOutline.IsDone());
  const TopoDS_Shape aDisc =
    BRepPrimAPI_MakePrism(
      BRepBuilderAPI_MakeFace(gp_Pln(gp::XOY()),
                              BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(anOutline.Curve()))),
      gp_Vec(0.0, 0.0, 10.0))
      .Shape();
  for (const double aWall : {-0.2, 0.2})
  {
    SCOPED_TRACE(aWall);
    BRepOffsetAPI_MakeThickSolid aMaker;
    aMaker.MakeThickSolidByJoin(aDisc, PlanesAt(aDisc, {10.0}), aWall, 1.e-3);
    ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
  }
}

// No wall comes turned inside out: a plate with no face opened is hollow, its skin round it or
// inside it, and a block opened at five faces is a wall on the sixth.
TEST(BRepOffsetAPI_MakeThickSolidTest, AWallHoldsAVolumeWhateverIsOpened)
{
  const TopoDS_Shape             aPlate = BoxOf(0, 0, 0, 60, 40, 10);
  const TopoDS_Shape             aBlock = BoxOf(0, 0, 0, 10, 10, 10);
  NCollection_List<TopoDS_Shape> aFive;
  for (TopExp_Explorer anExp(aBlock, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    if (aFive.Extent() < 5)
    {
      aFive.Append(anExp.Current());
    }
  }
  for (const double aWall : {1.0, -1.0})
  {
    SCOPED_TRACE(aWall);
    BRepOffsetAPI_MakeThickSolid aHollow;
    aHollow.MakeThickSolidByJoin(aPlate,
                                 NCollection_List<TopoDS_Shape>(),
                                 aWall,
                                 1.e-3,
                                 BRepOffset_Skin,
                                 false,
                                 false,
                                 GeomAbs_Intersection);
    ASSERT_TRUE(aHollow.IsDone()) << "error " << aHollow.MakeOffset().Error();
    EXPECT_TRUE(BRepCheck_Analyzer(aHollow.Shape()).IsValid());
    EXPECT_NEAR(VolumeOf(aHollow.Shape()), aWall > 0.0 ? 7248.0 : 6368.0, 1.e-3);

    BRepOffsetAPI_MakeThickSolid aSlab;
    aSlab.MakeThickSolidByJoin(aBlock,
                               aFive,
                               aWall,
                               1.e-3,
                               BRepOffset_Skin,
                               false,
                               false,
                               GeomAbs_Intersection);
    ASSERT_TRUE(aSlab.IsDone()) << "error " << aSlab.MakeOffset().Error();
    EXPECT_NEAR(VolumeOf(aSlab.Shape()), 100.0, 1.e-6);
  }
}

// The cause the ordinary way gives is kept where the cap is not of rising and falling edges: the
// quarter R20 between a floor and a step opened, and a fillet opened and walled outward by
// intersection, are left with no offset face, and the answer says so.
TEST(BRepOffsetAPI_MakeThickSolidTest, ARoundCapLeftWithNoFaceOffsetIsRefusedForThatCause)
{
  const TopoDS_Shape aStep     = DrawnProfile({LineXZ(0, 0, 0, 10),
                                               LineXZ(0, 10, 40, 10),
                                               ArcXZ(40, 30, 20, 270, 90),
                                               LineXZ(60, 30, 70, 30),
                                               LineXZ(70, 30, 70, 0),
                                               LineXZ(70, 0, 0, 0)});
  const TopoDS_Shape aFilleted = RoundedPlate(4.0, [](const gp_Pnt& theMiddle) {
    return std::abs(theMiddle.Z() - 10.0) < 1.e-7 && std::abs(theMiddle.Y()) < 1.e-7;
  });

  BRepOffsetAPI_MakeThickSolid anInward;
  anInward.MakeThickSolidByJoin(aStep, RoundsOf(aStep, 20.0), -1.0, 1.e-3);
  EXPECT_FALSE(anInward.IsDone());
  EXPECT_EQ(anInward.MakeOffset().Error(), BRepOffset_NoOffsetFaces);

  BRepOffsetAPI_MakeThickSolid anOutward;
  anOutward.MakeThickSolidByJoin(aFilleted,
                                 RoundsOf(aFilleted, 4.0),
                                 1.0,
                                 1.e-3,
                                 BRepOffset_Skin,
                                 false,
                                 false,
                                 GeomAbs_Intersection);
  EXPECT_FALSE(anOutward.IsDone());
  EXPECT_EQ(anOutward.MakeOffset().Error(), BRepOffset_NoOffsetFaces);
}

// A boss with its foot rounded R1 on a corner of the plate and on its edge, walled 2 inward by
// arcs, wherever the seam of the boss stands. The seam cuts a round edge the bottom shares with the
// boss in two, and the section of the two offsets comes whole for each half: kept once, it trims
// both faces.
TEST(BRepOffsetAPI_MakeThickSolidTest, ARoundedFootOnTheSideOfThePlateIsWalledWhereverItsSeamStands)
{
  struct Case
  {
    gp_Pnt Foot;
    double Volume;
  };

  for (const Case& aCase :
       {Case{gp_Pnt(0.0, 0.0, 0.0), 9671.351}, Case{gp_Pnt(30.0, 40.0, 0.0), 9416.113}})
  {
    for (int aTurn = 0; aTurn < 360; aTurn += 45)
    {
      SCOPED_TRACE(testing::Message() << "the boss at " << aCase.Foot.X() << ", " << aCase.Foot.Y()
                                      << ", the seam at " << aTurn);
      const double anAngle = aTurn * M_PI / 180.0;
      const gp_Ax2 anAxis(aCase.Foot, gp::DZ(), gp_Dir(std::cos(anAngle), std::sin(anAngle), 0.0));
      const TopoDS_Shape aSharp =
        BRepAlgoAPI_Fuse(BoxOf(0, 0, 0, 60, 40, 10),
                         BRepPrimAPI_MakeCylinder(anAxis, 8.0, 20.0).Shape())
          .Shape();
      ShapeUpgrade_UnifySameDomain aUnify(WithRoundedFoot(aSharp), true, true, false);
      aUnify.Build();
      const TopoDS_Shape aBody = aUnify.Shape();
      ASSERT_TRUE(BRepCheck_Analyzer(aBody).IsValid());
      BRepOffsetAPI_MakeThickSolid aMaker;
      aMaker.MakeThickSolidByJoin(aBody, PlanesAt(aBody, {10.0}), -2.0, 1.e-3);
      EXPECT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
      if (aMaker.IsDone())
      {
        EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
        EXPECT_NEAR(VolumeOf(aMaker.Shape()), aCase.Volume, 1.e-2);
      }
    }
  }
}
