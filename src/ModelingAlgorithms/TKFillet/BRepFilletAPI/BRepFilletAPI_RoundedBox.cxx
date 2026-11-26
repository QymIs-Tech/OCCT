// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <BRepFilletAPI_RoundedBox.hxx>

#include <BRepAdaptor_Curve.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepBuilderAPI_MakeSolid.hxx>
#include <BRepBuilderAPI_Sewing.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <BRepLib.hxx>
#include <BRepTools_History.hxx>
#include <BRep_Tool.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <NCollection_IndexedDataMap.hxx>
#include <ShapeUpgrade_UnifySameDomain.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <NCollection_IndexedMap.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Shell.hxx>
#include <TopoDS_Solid.hxx>

#include <cmath>
#include <map>
#include <utility>
#include <vector>

namespace
{

//! How square the corner of a box must be, and how parallel a face or an edge to an axis of its
//! frame: the products of unit directions of a box made or turned stay within 1e-15 of 0 or 1.
constexpr double THE_SQUARE = 1.e-12;

//! The frame of a box: a corner, three right-handed directions and the sides along them.
struct BoxFrame
{
  gp_Pnt Corner;
  gp_Dir Axis[3];
  double Side[3] = {0.0, 0.0, 0.0};
};

//! Whether theShape is a box within theTol, and its frame.
bool FrameOf(const TopoDS_Shape& theShape, const double theTol, BoxFrame& theFrame)
{
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aSolids, aFaces, anEdges, aVertices;
  TopExp::MapShapes(theShape, TopAbs_SOLID, aSolids);
  TopExp::MapShapes(theShape, TopAbs_FACE, aFaces);
  TopExp::MapShapes(theShape, TopAbs_EDGE, anEdges);
  TopExp::MapShapes(theShape, TopAbs_VERTEX, aVertices);
  if (aSolids.Extent() != 1 || aFaces.Extent() != 6 || anEdges.Extent() != 12
      || aVertices.Extent() != 8)
  {
    return false;
  }
  for (int i = 1; i <= aFaces.Extent(); ++i)
  {
    if (BRepAdaptor_Surface(TopoDS::Face(aFaces(i))).GetType() != GeomAbs_Plane)
    {
      return false;
    }
  }
  for (int i = 1; i <= anEdges.Extent(); ++i)
  {
    if (BRepAdaptor_Curve(TopoDS::Edge(anEdges(i))).GetType() != GeomAbs_Line)
    {
      return false;
    }
  }
  NCollection_IndexedDataMap<TopoDS_Shape, NCollection_List<TopoDS_Shape>, TopTools_ShapeMapHasher>
    aV2E;
  TopExp::MapShapesAndAncestors(theShape, TopAbs_VERTEX, TopAbs_EDGE, aV2E);
  const TopoDS_Vertex aV0 = TopoDS::Vertex(aVertices(1));
  theFrame.Corner         = BRep_Tool::Pnt(aV0);
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> anAtCorner;
  for (NCollection_List<TopoDS_Shape>::Iterator anIt(aV2E.FindFromKey(aV0)); anIt.More();
       anIt.Next())
  {
    anAtCorner.Add(anIt.Value());
  }
  if (anAtCorner.Extent() != 3)
  {
    return false;
  }
  for (int j = 1; j <= 3; ++j)
  {
    TopoDS_Vertex aFirst, aLast;
    TopExp::Vertices(TopoDS::Edge(anAtCorner(j)), aFirst, aLast);
    const gp_Vec aSide(theFrame.Corner, BRep_Tool::Pnt(aFirst.IsSame(aV0) ? aLast : aFirst));
    if (aSide.Magnitude() <= theTol)
    {
      return false;
    }
    theFrame.Side[j - 1] = aSide.Magnitude();
    theFrame.Axis[j - 1] = gp_Dir(aSide);
  }
  if ((theFrame.Axis[0] ^ theFrame.Axis[1]).IsOpposite(theFrame.Axis[2], THE_SQUARE))
  {
    std::swap(theFrame.Axis[0], theFrame.Axis[1]);
    std::swap(theFrame.Side[0], theFrame.Side[1]);
  }
  if (!(theFrame.Axis[0] ^ theFrame.Axis[1]).IsEqual(theFrame.Axis[2], THE_SQUARE))
  {
    return false;
  }
  for (int i = 1; i <= aVertices.Extent(); ++i)
  {
    const gp_Vec anOff(theFrame.Corner, BRep_Tool::Pnt(TopoDS::Vertex(aVertices(i))));
    for (int d = 0; d < 3; ++d)
    {
      const double anAlong = anOff.Dot(gp_Vec(theFrame.Axis[d]));
      if (std::abs(anAlong) > theTol && std::abs(anAlong - theFrame.Side[d]) > theTol)
      {
        return false;
      }
    }
  }
  return true;
}

//! The angles in the frame (a, b) of the quarter between the directions (2 theA - 1) a and
//! (2 theB - 1) b.
std::pair<double, double> Quadrant(const int theA, const int theB)
{
  const double aLo = theA != 0 ? (theB != 0 ? 0.0 : 1.5 * M_PI) : (theB != 0 ? 0.5 * M_PI : M_PI);
  return {aLo, aLo + 0.5 * M_PI};
}

//! A surface laid once for the pieces that coincide on it: its kind, its centre, its axis.
struct Shared
{
  int                       Kind;
  gp_Pnt                    Centre;
  int                       Axis;
  occ::handle<Geom_Surface> Surface;
};

} // namespace

//=================================================================================================

bool BRepFilletAPI_RoundedBox::Lay(const TopoDS_Shape&      theBody,
                                   const double             theRadius,
                                   const double             theTol,
                                   BRepFilletAPI_LaidShape& theLaid)
{
  theLaid.Clear();
  BoxFrame aFrame;
  if (theRadius <= theTol || !FrameOf(theBody, theTol, aFrame))
  {
    return false;
  }
  const double R = theRadius;
  double       aW[3];
  for (int d = 0; d < 3; ++d)
  {
    aW[d] = aFrame.Side[d] - 2.0 * R;
    if (std::abs(aW[d]) <= theTol)
    {
      aW[d] = 0.0;
    }
    if (aW[d] < 0.0)
    {
      return false;
    }
  }
  // at half its least side only: below it the walk builds the box, and lays what it is asked
  // besides (a corner set back, a section of another curve)
  if (aW[0] > 0.0 && aW[1] > 0.0 && aW[2] > 0.0)
  {
    return false;
  }
  const gp_Dir* e  = aFrame.Axis;
  const auto    at = [&](const double theA, const double theB, const double theC) {
    return gp_Pnt(aFrame.Corner.XYZ() + theA * e[0].XYZ() + theB * e[1].XYZ() + theC * e[2].XYZ());
  };
  const auto corner = [&](const int s0, const int s1, const int s2) {
    return at(R + s0 * aW[0], R + s1 * aW[1], R + s2 * aW[2]);
  };
  std::vector<Shared> aShared;
  const auto          surfaceAt = [&](const int     theKind,
                                      const gp_Pnt& theCentre,
                                      const int     theAxis) -> occ::handle<Geom_Surface>& {
    for (Shared& aOne : aShared)
    {
      if (aOne.Kind == theKind && aOne.Axis == theAxis && aOne.Centre.Distance(theCentre) <= theTol)
      {
        return aOne.Surface;
      }
    }
    aShared.push_back(Shared{theKind, theCentre, theAxis, occ::handle<Geom_Surface>()});
    return aShared.back().Surface;
  };
  BRepBuilderAPI_Sewing aSew(theTol);
  // keys: a plane d * 2 + s; a cylinder d * 4 + sp * 2 + sq; a sphere sx * 4 + sy * 2 + sz
  std::map<int, TopoDS_Face> aPlanes, aCylinders, aSpheres;
  for (int d = 0; d < 3; ++d)
  {
    const int p = (d + 1) % 3, q = (d + 2) % 3;
    for (int s = 0; s < 2; ++s)
    {
      if (aW[p] <= 0.0 || aW[q] <= 0.0)
      {
        continue;
      }
      double c[3] = {0.0, 0.0, 0.0};
      c[d]        = s * aFrame.Side[d];
      const occ::handle<Geom_Plane> aPlane =
        new Geom_Plane(gp_Ax3(at(c[0], c[1], c[2]), e[d], e[p]));
      aPlanes[d * 2 + s] =
        BRepBuilderAPI_MakeFace(aPlane, R, R + aW[p], R, R + aW[q], theTol).Face();
      aSew.Add(aPlanes[d * 2 + s]);
    }
    for (int sp = 0; sp < 2; ++sp)
    {
      for (int sq = 0; sq < 2; ++sq)
      {
        if (aW[d] <= 0.0)
        {
          continue;
        }
        int s3[3];
        s3[d]                           = 0;
        s3[p]                           = sp;
        s3[q]                           = sq;
        const gp_Pnt               aC   = corner(s3[0], s3[1], s3[2]);
        occ::handle<Geom_Surface>& aCyl = surfaceAt(1, aC, d);
        if (aCyl.IsNull())
        {
          aCyl = new Geom_CylindricalSurface(gp_Ax3(aC, e[d], e[p]), R);
        }
        const std::pair<double, double> anAngles = Quadrant(sp, sq);
        const int                       aKey     = d * 4 + sp * 2 + sq;
        aCylinders[aKey] =
          BRepBuilderAPI_MakeFace(aCyl, anAngles.first, anAngles.second, 0.0, aW[d], theTol).Face();
        aSew.Add(aCylinders[aKey]);
      }
    }
  }
  for (int sx = 0; sx < 2; ++sx)
  {
    for (int sy = 0; sy < 2; ++sy)
    {
      for (int sz = 0; sz < 2; ++sz)
      {
        const gp_Pnt               aC      = corner(sx, sy, sz);
        occ::handle<Geom_Surface>& aSphere = surfaceAt(2, aC, 2);
        if (aSphere.IsNull())
        {
          aSphere = new Geom_SphericalSurface(gp_Ax3(aC, e[2], e[0]), R);
        }
        const std::pair<double, double> anAngles = Quadrant(sx, sy);
        const int                       aKey     = sx * 4 + sy * 2 + sz;
        aSpheres[aKey] = BRepBuilderAPI_MakeFace(aSphere,
                                                 anAngles.first,
                                                 anAngles.second,
                                                 sz != 0 ? 0.0 : -0.5 * M_PI,
                                                 sz != 0 ? 0.5 * M_PI : 0.0,
                                                 theTol)
                           .Face();
        aSew.Add(aSpheres[aKey]);
      }
    }
  }
  aSew.Perform();
  TopoDS_Shell aShell;
  for (TopExp_Explorer anExp(aSew.SewedShape(), TopAbs_SHELL); anExp.More(); anExp.Next())
  {
    if (!aShell.IsNull())
    {
      return false;
    }
    aShell = TopoDS::Shell(anExp.Current());
  }
  if (aShell.IsNull())
  {
    return false;
  }
  TopoDS_Solid aSolid = BRepBuilderAPI_MakeSolid(aShell).Solid();
  // a shell not closed has no inside to orient
  if (!BRepLib::OrientClosedSolid(aSolid))
  {
    return false;
  }
  ShapeUpgrade_UnifySameDomain anUnify(aSolid, true, true, true);
  anUnify.Build();
  const TopoDS_Shape aLaid = anUnify.Shape();
  if (!BRepCheck_Analyzer(aLaid).IsValid())
  {
    return false;
  }
  theLaid.Lay(aLaid);
  const occ::handle<BRepTools_History>                          aMerged = anUnify.History();
  NCollection_IndexedMap<TopoDS_Shape, TopTools_ShapeMapHasher> aResult;
  TopExp::MapShapes(aLaid, TopAbs_FACE, aResult);
  // a piece laid, through the sewing and the merge, to the faces of the result
  const auto through = [&](const std::map<int, TopoDS_Face>& thePieces, const int theKey) {
    NCollection_List<TopoDS_Shape> anImages;
    const auto                     aPiece = thePieces.find(theKey);
    if (aPiece == thePieces.end())
    {
      return anImages;
    }
    const TopoDS_Shape aSewn = aSew.Modified(aPiece->second);
    if (aMerged->IsRemoved(aSewn))
    {
      return anImages;
    }
    const NCollection_List<TopoDS_Shape>& aModified = aMerged->Modified(aSewn);
    if (aModified.IsEmpty())
    {
      if (aResult.Contains(aSewn))
      {
        anImages.Append(aSewn);
      }
    }
    for (NCollection_List<TopoDS_Shape>::Iterator anIt(aModified); anIt.More(); anIt.Next())
    {
      if (aResult.Contains(anIt.Value()))
      {
        anImages.Append(anIt.Value());
      }
    }
    return anImages;
  };
  // the shapes of the box to their pieces, by where they stand in the frame
  const auto side = [&](const gp_Pnt& thePoint, const int theAxis) {
    return gp_Vec(aFrame.Corner, thePoint).Dot(gp_Vec(e[theAxis])) > 0.5 * aFrame.Side[theAxis] ? 1
                                                                                                : 0;
  };
  const auto axisOf = [&](const gp_Dir& theDir) {
    return theDir.IsParallel(e[0], THE_SQUARE) ? 0 : (theDir.IsParallel(e[1], THE_SQUARE) ? 1 : 2);
  };
  for (TopExp_Explorer anExp(theBody, TopAbs_FACE); anExp.More(); anExp.Next())
  {
    const gp_Pln aPlane = BRepAdaptor_Surface(TopoDS::Face(anExp.Current())).Plane();
    const int    d      = axisOf(aPlane.Axis().Direction());
    theLaid.Bind(anExp.Current(), through(aPlanes, d * 2 + side(aPlane.Location(), d)));
  }
  for (TopExp_Explorer anExp(theBody, TopAbs_EDGE); anExp.More(); anExp.Next())
  {
    if (theLaid.IsBound(anExp.Current()))
    {
      continue;
    }
    const BRepAdaptor_Curve aCurve(TopoDS::Edge(anExp.Current()));
    const gp_Pnt aMid = aCurve.Value(0.5 * (aCurve.FirstParameter() + aCurve.LastParameter()));
    const int    d    = axisOf(aCurve.Line().Direction());
    theLaid.Bind(
      anExp.Current(),
      through(aCylinders, d * 4 + side(aMid, (d + 1) % 3) * 2 + side(aMid, (d + 2) % 3)));
  }
  for (TopExp_Explorer anExp(theBody, TopAbs_VERTEX); anExp.More(); anExp.Next())
  {
    if (theLaid.IsBound(anExp.Current()))
    {
      continue;
    }
    const gp_Pnt aP = BRep_Tool::Pnt(TopoDS::Vertex(anExp.Current()));
    theLaid.Bind(anExp.Current(),
                 through(aSpheres, side(aP, 0) * 4 + side(aP, 1) * 2 + side(aP, 2)));
  }
  return true;
}
