// Copyright (c) 2026 QymCAD
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

// A fillet of two legs: the line it touches its first face along stands the first leg from the
// edge, the line on the other face the second, and its section is the image of the arc stretched
// to them (on faces at 90 deg a quarter of an ellipse of half-axes the two legs).

#include <cmath>

#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakePolygon.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepFilletAPI_MakeFillet.hxx>
#include <BRepGProp.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <BRepPrimAPI_MakePrism.hxx>
#include <BRep_Tool.hxx>
#include <GProp_GProps.hxx>
#include <Geom_Plane.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Pln.hxx>

#include <gtest/gtest.h>

namespace
{
//! The side of the box of 20 a face lies on: the plane through `Point` facing `Normal`.
struct Side
{
  gp_Pnt Point;
  gp_Dir Normal;
};

//! The planar face of `Shape` lying on `On`; null when none does.
TopoDS_Face FaceOn(const TopoDS_Shape& Shape, const Side& On)
{
  for (TopExp_Explorer ex(Shape, TopAbs_FACE); ex.More(); ex.Next())
  {
    const TopoDS_Face face  = TopoDS::Face(ex.Current());
    const auto        plane = occ::down_cast<Geom_Plane>(BRep_Tool::Surface(face));
    if (plane.IsNull())
      continue;
    const gp_Pln pln = plane->Pln();
    if (pln.Axis().Direction().IsParallel(On.Normal, 1e-9) && pln.Distance(On.Point) < 1e-9)
      return face;
  }
  return TopoDS_Face();
}

//! The edge both faces bound; null when they share none.
TopoDS_Edge CommonEdge(const TopoDS_Face& One, const TopoDS_Face& Other)
{
  for (TopExp_Explorer a(One, TopAbs_EDGE); a.More(); a.Next())
    for (TopExp_Explorer b(Other, TopAbs_EDGE); b.More(); b.Next())
      if (a.Current().IsSame(b.Current()))
        return TopoDS::Edge(a.Current());
  return TopoDS_Edge();
}

double AreaOf(const TopoDS_Shape& Face)
{
  GProp_GProps props;
  BRepGProp::SurfaceProperties(Face, props);
  return props.Mass();
}

double VolumeOf(const TopoDS_Shape& Solid)
{
  GProp_GProps props;
  BRepGProp::VolumeProperties(Solid, props);
  return props.Mass();
}

const Side TOP{gp_Pnt(0, 0, 20), gp_Dir(0, 0, 1)};
const Side FRONT{gp_Pnt(0, 0, 0), gp_Dir(0, -1, 0)};

//! What the rounding of the top front edge of the box of 20 by legs 2 on `First` and 4 on the
//! other face measures.
struct Measured
{
  bool   Done   = false;
  bool   Valid  = false;
  double Top    = 0.0;
  double Front  = 0.0;
  double Volume = 0.0;
};

Measured RoundedWithFirstOn(const Side& First)
{
  const TopoDS_Shape box   = BRepPrimAPI_MakeBox(20.0, 20.0, 20.0).Shape();
  const TopoDS_Face  top   = FaceOn(box, TOP);
  const TopoDS_Face  front = FaceOn(box, FRONT);
  const TopoDS_Edge  edge  = CommonEdge(top, front);
  Measured           m;
  if (edge.IsNull())
    return m;
  BRepFilletAPI_MakeFillet fillet(box);
  fillet.AddLegs(2.0, 4.0, edge, FaceOn(box, First));
  try
  {
    fillet.Build();
  }
  catch (const Standard_Failure&)
  {
    return m;
  }
  m.Done = fillet.IsDone();
  if (!m.Done)
    return m;
  const TopoDS_Shape made = fillet.Shape();
  m.Valid                 = BRepCheck_Analyzer(made).IsValid();
  m.Top                   = AreaOf(FaceOn(made, TOP));
  m.Front                 = AreaOf(FaceOn(made, FRONT));
  m.Volume                = VolumeOf(made);
  return m;
}
} // namespace

//! Legs 2 on the top and 4 on the front: the top loses a strip of 2, the front one of 4, and the
//! box loses 20 x 2 x 4 x (1 - pi/4) - what a quarter ellipse of half-axes 2 and 4 leaves of its
//! rectangle, along the 20 of the edge.
TEST(BRepFilletAPI_MakeFilletLegsTest, TwoLegsStandOnTheirFacesAndTheSectionIsAQuarterEllipse)
{
  const Measured m = RoundedWithFirstOn(TOP);
  ASSERT_TRUE(m.Done);
  EXPECT_TRUE(m.Valid);
  EXPECT_NEAR(m.Top, 20.0 * 18.0, 1e-3);
  EXPECT_NEAR(m.Front, 20.0 * 16.0, 1e-3);
  EXPECT_NEAR(m.Volume, 8000.0 - 20.0 * 2.0 * 4.0 * (1.0 - M_PI / 4.0), 1e-2);
}

//! The same legs with the first on the front stand the other way round.
TEST(BRepFilletAPI_MakeFilletLegsTest, TheFirstLegOnTheOtherFaceTurnsTheLegsAround)
{
  const Measured m = RoundedWithFirstOn(FRONT);
  ASSERT_TRUE(m.Done);
  EXPECT_TRUE(m.Valid);
  EXPECT_NEAR(m.Top, 20.0 * 16.0, 1e-3);
  EXPECT_NEAR(m.Front, 20.0 * 18.0, 1e-3);
  EXPECT_NEAR(m.Volume, 8000.0 - 20.0 * 2.0 * 4.0 * (1.0 - M_PI / 4.0), 1e-2);
}

namespace
{
//! The bar of 20 along X whose section is the trapezoid (0, 0), (20, 0), (20, 20), (10, 20) in YZ:
//! its top (z = 20, 10 wide) meets its slanted front, 10 x 20 across, at the edge at y = 10 - an
//! inside angle of 180 deg less atan(20 / 10), 116.57 deg.
TopoDS_Shape SlantedBar()
{
  BRepBuilderAPI_MakePolygon outline(gp_Pnt(0, 0, 0),
                                     gp_Pnt(0, 20, 0),
                                     gp_Pnt(0, 20, 20),
                                     gp_Pnt(0, 10, 20),
                                     true);
  const TopoDS_Face          section = BRepBuilderAPI_MakeFace(outline.Wire()).Face();
  return BRepPrimAPI_MakePrism(section, gp_Vec(20, 0, 0)).Shape();
}

const Side SLANT{gp_Pnt(0, 0, 0), gp_Dir(0, -2, 1)};
} // namespace

//! Legs 2 on the top and 4 on the slanted front stand along the faces, whatever the angle of the
//! edge: the top loses a strip of 2, the front one of 4, and the bar loses what the section of the
//! arc stretched to the legs leaves of their triangle (corner at the edge, angle a inside) - the
//! share the arc turning pi - a leaves of its own triangle, for affine maps keep shares of area.
TEST(BRepFilletAPI_MakeFilletLegsTest, TwoLegsStandAlongTheFacesOfAnEdgeOfAnyAngle)
{
  const TopoDS_Shape bar   = SlantedBar();
  const TopoDS_Face  top   = FaceOn(bar, TOP);
  const TopoDS_Face  front = FaceOn(bar, SLANT);
  const TopoDS_Edge  edge  = CommonEdge(top, front);
  ASSERT_FALSE(edge.IsNull());
  BRepFilletAPI_MakeFillet fillet(bar);
  fillet.AddLegs(2.0, 4.0, edge, top);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());
  const TopoDS_Shape made = fillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(made).IsValid());
  const double slant = std::sqrt(500.0);
  EXPECT_NEAR(AreaOf(FaceOn(made, TOP)), 20.0 * (10.0 - 2.0), 1e-3);
  EXPECT_NEAR(AreaOf(FaceOn(made, SLANT)), 20.0 * (slant - 4.0), 1e-3);
  const double inside = M_PI - std::atan2(20.0, 10.0);
  const double half   = 0.5 * (M_PI - inside);
  const double share =
    (std::tan(half) - half) / (0.5 * std::tan(half) * std::tan(half) * std::sin(inside));
  const double triangle = 0.5 * 2.0 * 4.0 * std::sin(inside);
  EXPECT_NEAR(VolumeOf(made), 20.0 * 300.0 - 20.0 * share * triangle, 1e-2);
}

//! Legs 2 on the top of a cylinder R10 x 20 and 3 down its side stand along the faces of its round
//! edge: the section is a quarter of an ellipse in every plane through the axis - the derivatives
//! of the section along a curved spine laid right - and the cylinder loses, by Pappus, the corner
//! the ellipse leaves (2 x 3 x (1 - pi/4)) turned about the axis at the radius of its centroid,
//! 10 - 2 + 2 / (6 (1 - pi/4)).
TEST(BRepFilletAPI_MakeFilletLegsTest, TwoLegsStandAlongTheFacesOfARoundEdge)
{
  const TopoDS_Shape cylinder = BRepPrimAPI_MakeCylinder(10.0, 20.0).Shape();
  const TopoDS_Face  top      = FaceOn(cylinder, TOP);
  ASSERT_FALSE(top.IsNull());
  TopoDS_Edge rim;
  for (TopExp_Explorer ex(top, TopAbs_EDGE); ex.More() && rim.IsNull(); ex.Next())
    rim = TopoDS::Edge(ex.Current());
  ASSERT_FALSE(rim.IsNull());
  BRepFilletAPI_MakeFillet fillet(cylinder);
  fillet.AddLegs(2.0, 3.0, rim, top);
  fillet.Build();
  ASSERT_TRUE(fillet.IsDone());
  const TopoDS_Shape made = fillet.Shape();
  EXPECT_TRUE(BRepCheck_Analyzer(made).IsValid());
  EXPECT_NEAR(AreaOf(FaceOn(made, TOP)), M_PI * 8.0 * 8.0, 1e-3);
  const double corner   = 2.0 * 3.0 * (1.0 - M_PI / 4.0);
  const double centroid = 10.0 - 2.0 + 2.0 / (6.0 * (1.0 - M_PI / 4.0));
  EXPECT_NEAR(VolumeOf(made), M_PI * 100.0 * 20.0 - 2.0 * M_PI * centroid * corner, 5e-2);
}
