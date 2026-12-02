// Copyright (c) 2026 QymCAD
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BlendFunc_SectionFamily_HeaderFile
#define _BlendFunc_SectionFamily_HeaderFile

#include <gp_Pnt.hxx>
#include <gp_Vec.hxx>

//! The curve a fillet's section is across it, between the lines it touches its two faces along: the
//! arc of the ball rolled at its radius, or another curve between the same two contact points and
//! tangent to the faces there.
enum BlendFunc_SectionKind
{
  //! The arc of a circle of the radius (the kernel's own section).
  BlendFunc_CircleSection,
  //! A conic of shoulder Rho: the rational quadratic of the contact points and the meeting of the
  //! tangents, weights 1, Rho / (1 - Rho), 1 (Rho = 0.4142 at 90 deg is the circle).
  BlendFunc_ConicSection,
  //! A curve of curvature zero at both contact points, continuous in curvature with planar faces:
  //! the rational quartic with three poles on each tangent, its shoulder that of the circle.
  BlendFunc_CurvatureContinuousSection
};

//! The section family of a fillet and its parameter.
struct BlendFunc_SectionFamily
{
  //! The curve of the section.
  BlendFunc_SectionKind Kind = BlendFunc_CircleSection;
  //! The shoulder of a conic, in (0, 1): where the section crosses the line from the middle of its
  //! chord to the meeting of the tangents, as a share of that line.
  double Rho = 0.0;
  //! The share of each tangent from its contact point to the meeting of the tangents the second
  //! pole of a curvature-continuous section stands at (0.15: the end curvature is zero for any
  //! share, the largest across stays within 1.08 .. 1.45 / R from 30 to 150 deg).
  double Leg = 0.15;
  //! Whether the fillet stands two legs apart: its line of contact on the first face the first leg
  //! from the edge, on the second the second. Its section is then laid on the contact points and
  //! the meeting of the tangents as a conic is - of the circle's weight for the arc stretched to
  //! the legs (on faces at 90 deg a quarter of an ellipse), of Rho for a conic - and is never the
  //! arc of a radius the particular cases of the kernel lay.
  bool TwoLegs = false;

  //! Whether the section is the kernel's own arc.
  bool IsCircle() const { return Kind == BlendFunc_CircleSection && !TwoLegs; }
};

//! The section of a fillet as the arc of one span (`GeomFill::GetCircle` with
//! `Convert_TgtThetaOver2_1`): its three poles - the contact points and the meeting of the
//! tangents - the weight of the middle one, and their first and second derivatives along the
//! spine where they are asked (Order 0, 1 or 2).
struct BlendFunc_CircleSpan
{
  gp_Pnt Poles[3];
  gp_Vec DPoles[3];
  gp_Vec D2Poles[3];
  double Weight   = 1.0;
  double DWeight  = 0.0;
  double D2Weight = 0.0;
  int    Order    = 0;
};

//! Where a fillet of two legs touches its faces at a point of its walk: the contact points, the
//! unit normals of the faces there and the unit normal of the plane of the section, each with its
//! derivative along the spine where Order is 1.
struct BlendFunc_LegsContacts
{
  gp_Pnt P1, P2;
  gp_Vec DP1, DP2;
  gp_Vec N1, DN1, N2, DN2;
  gp_Vec Plane, DPlane;
  int    Order = 0;
};

class Adaptor3d_Surface;

//! Where a section touches one of its faces, for a curvature-continuous section to bend there as
//! the face does across the line of contact: the face, the parameters of the contact point on it
//! and their first and second derivatives along the spine (to the order of the arc). No face (a
//! section ending on an edge or a free curve) bends the section as a plane would: not at all.
struct BlendFunc_SectionContact
{
  const Adaptor3d_Surface* Surface = nullptr;
  double                   U       = 0.0;
  double                   V       = 0.0;
  double                   DU      = 0.0;
  double                   DV      = 0.0;
  double                   D2U     = 0.0;
  double                   D2V     = 0.0;
};

//! The two contacts of a section: at its first pole and at its last.
struct BlendFunc_SectionContacts
{
  BlendFunc_SectionContact First;
  BlendFunc_SectionContact Last;
};

//! THE ENDS OF A SECTION ONE OR BOTH OF WHICH RUN ON AN EDGE: each its point and the normal, in the
//! plane of the section, of the reference face the edge bounds there - a null normal where the end
//! is a contact on its own face.
struct BlendFunc_SectionEnds
{
  gp_Pnt First;
  gp_Vec FirstReference;
  gp_Pnt Last;
  gp_Vec LastReference;
};

//! A STATE OF A FILLET WHOSE SECOND END RUNS ON AN EDGE, as its section is laid there: the face and
//! the contact on it, the tangent of the spine, the point of the edge, the radius signed as the
//! function holds it and whether its plane is turned (an odd choice of the function), and the
//! reference face the edge bounds with the point of the edge on it.
struct BlendFunc_RestrictedState
{
  const Adaptor3d_Surface* Surface = nullptr;
  double                   U       = 0.0;
  double                   V       = 0.0;
  gp_Vec                   Spine;
  gp_Pnt                   OnEdge;
  double                   Radius  = 0.0;
  bool                     Turned  = false;
  const Adaptor3d_Surface* Reference = nullptr;
  double                   RefU      = 0.0;
  double                   RefV      = 0.0;
};

#endif // _BlendFunc_SectionFamily_HeaderFile
