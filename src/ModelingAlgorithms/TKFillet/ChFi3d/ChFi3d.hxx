// Created on: 1993-11-09
// Created by: Laurent BOURESCHE
// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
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

#ifndef _ChFi3d_HeaderFile
#define _ChFi3d_HeaderFile

#include <Standard.hxx>
#include <Standard_DefineAlloc.hxx>
#include <Standard_Handle.hxx>

#include <TopAbs_Orientation.hxx>
#include <Standard_Boolean.hxx>
#include <ChFiDS_TypeOfConcavity.hxx>
#include <GeomAbs_Shape.hxx>
class BRepAdaptor_Surface;
class TopoDS_Edge;
class TopoDS_Face;
class ChFi3d_FaceTools;

//! creation of spatial fillets on a solid.
class ChFi3d
{
public:
  DEFINE_STANDARD_ALLOC

  //! Defines the type of concavity in the edge of connection of two faces
  Standard_EXPORT static ChFiDS_TypeOfConcavity DefineConnectType(const TopoDS_Edge& E,
                                                                  const TopoDS_Face& F1,
                                                                  const TopoDS_Face& F2,
                                                                  const double       SinTol,
                                                                  const bool         CorrectPoint);

  //! The type of connection of F1 and F2 along E read at theParOnC, a parameter of the 3D curve of E
  //! (and of its curves on the faces, the edge same-parameter), as DefineConnectType reads it at the
  //! middle: the concavity of an edge that turns from convex to concave along its length is read piece
  //! by piece.
  Standard_EXPORT static ChFiDS_TypeOfConcavity DefineConnectTypeAt(const TopoDS_Edge& E,
                                                                    const TopoDS_Face& F1,
                                                                    const TopoDS_Face& F2,
                                                                    const double       SinTol,
                                                                    const bool         CorrectPoint,
                                                                    const double       theParOnC);

  //! Returns true if theEdge between theFace1 and theFace2 is tangent
  Standard_EXPORT static bool IsTangentFaces(const TopoDS_Edge&  theEdge,
                                             const TopoDS_Face&  theFace1,
                                             const TopoDS_Face&  theFace2,
                                             const GeomAbs_Shape Order = GeomAbs_G1);

  //! Returns Reversed in Or1 and(or) Or2 if
  //! the concave edge defined by the interior of faces F1 and F2,
  //! in the neighbourhood of their boundary E is of the edge opposite to the
  //! normal of their surface support. The orientation of
  //! faces is not taken into consideration in the calculation. The
  //! function returns 0 if the calculation fails (tangence),
  //! if not, it returns the number of choice of the fillet
  //! or chamfer corresponding to the orientations calculated
  //! and to the tangent to the guide line read in E.
  //! theTools, where given, are the tools of the faces of the build: the orientations of E in the
  //! faces are read off their index of edges, not by walking the faces - a rounding of every top
  //! edge of a grid of 400 pockets walks its top face of 1604 edges at every end of every stripe;
  //! the same orientations either way.
  Standard_EXPORT static int ConcaveSide(const BRepAdaptor_Surface& S1,
                                         const BRepAdaptor_Surface& S2,
                                         const TopoDS_Edge&         E,
                                         TopAbs_Orientation&        Or1,
                                         TopAbs_Orientation&        Or2,
                                         ChFi3d_FaceTools*          theTools = nullptr);

  //! Same as ConcaveSide, but the orientations are
  //! logically deduced from the result of the call of
  //! ConcaveSide on the first pair of faces of the fillet or
  //! chamnfer.
  Standard_EXPORT static int NextSide(TopAbs_Orientation&      Or1,
                                      TopAbs_Orientation&      Or2,
                                      const TopAbs_Orientation OrSave1,
                                      const TopAbs_Orientation OrSave2,
                                      const int                ChoixSauv);

  //! Same as the other NextSide, but the calculation is done
  //! on an edge only.
  Standard_EXPORT static void NextSide(TopAbs_Orientation&      Or,
                                       const TopAbs_Orientation OrSave,
                                       const TopAbs_Orientation OrFace);

  //! Enables to determine while processing an angle, if
  //! two fillets or chamfers constituting a face have
  //! identic or opposed concave edges.
  Standard_EXPORT static bool SameSide(const TopAbs_Orientation Or,
                                       const TopAbs_Orientation OrSave1,
                                       const TopAbs_Orientation OrSave2,
                                       const TopAbs_Orientation OrFace1,
                                       const TopAbs_Orientation OrFace2);
};

#endif // _ChFi3d_HeaderFile
