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
#include <gp_Ax2.hxx>
#include <gp_Pnt.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <TopoDS_Compound.hxx>
#include <BRep_Builder.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_Copy.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepOffset_MakeOffset.hxx>
#include <BRepOffsetAPI_MakeThickSolid.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <GProp_GProps.hxx>
#include <NCollection_List.hxx>
#include <Poly_Triangulation.hxx>
#include <Precision.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopExp_Explorer.hxx>
#include <TopLoc_Location.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>

#include <cmath>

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

// A face held at its place beside a wall of the whole offset inward: the bosses R8 standing on a
// plate 60 x 40 x 10, their feet rounded R1, opened at the top of the plate and walled 2 inward.
// The edges between a face of its own offset (the opened top, 0) and one of the whole (-2) are
// offset by the larger size, 2, read unsigned; read signed it is max(0, -2) = 0, and the prism of
// no length the analysis builds of them throws. The wall comes out sound, hollowing the body.
TEST(BRepOffsetAPI_MakeThickSolidTest,
     AWallInwardBesideAFaceHeldOpenOffsetsTheEdgesBetweenThemByItsSize)
{
  const PlateWithRoundedFeet aPlate = PlateWithRoundedBossFeet();
  ASSERT_FALSE(aPlate.Top.IsNull());
  NCollection_List<TopoDS_Shape> anOpen;
  anOpen.Append(aPlate.Top);
  BRepOffsetAPI_MakeThickSolid aMaker;
  ASSERT_NO_THROW({
    aMaker.MakeThickSolidByJoin(aPlate.Body, anOpen, -2.0, 1.e-3);
    aMaker.Build();
  });
  ASSERT_TRUE(aMaker.IsDone()) << "error " << aMaker.MakeOffset().Error();
  EXPECT_TRUE(BRepCheck_Analyzer(aMaker.Shape()).IsValid());
  GProp_GProps aBefore, anAfter;
  BRepGProp::VolumeProperties(aPlate.Body, aBefore);
  BRepGProp::VolumeProperties(aMaker.Shape(), anAfter);
  EXPECT_GT(anAfter.Mass(), 0.0);
  EXPECT_LT(anAfter.Mass(), aBefore.Mass()) << "the wall hollowed nothing";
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
