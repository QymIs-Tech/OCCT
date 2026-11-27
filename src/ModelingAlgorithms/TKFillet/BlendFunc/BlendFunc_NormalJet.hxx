// Copyright (c) 2026 the QymCAD fork of Open CASCADE Technology
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BlendFunc_NormalJet_HeaderFile
#define _BlendFunc_NormalJet_HeaderFile

#include <gp_Vec.hxx>

//! THE NORMAL OF A CONTACT OF THE BALL AND THE PLANE OF ITS CIRCLE, shared by the functions of a
//! constant radius rolled on two surfaces or on a surface and an edge, and their inverses: the unit
//! normal of a surface and its first and second derivatives, from the cross product of the first
//! derivatives of the surface and the derivatives of that product; the plane of the circle through
//! the contacts and its derivatives.
namespace BlendFunc_NormalJet
{
//! The unit normal of a contact, n = -N / |N| from the cross product N of the first derivatives
//! of its surface (towards the centre of the ball for a radius of the sign the walk is set with),
//! and its derivatives as N moves.
struct NormalJet
{
  gp_Vec Unit;   //!< N / |N|
  gp_Vec Normal; //!< the unit normal of the contact, -N / |N|
  double Norm;   //!< |N|

  //! The derivative of n where N moves by theDN.
  gp_Vec Along(const gp_Vec& theDN) const { return -(theDN - Unit * Unit.Dot(theDN)) / Norm; }

  //! The second derivative of n in the directions a and b, from the derivatives of N in them
  //! (theDNa, theDNb) and across them (theDNab).
  gp_Vec Across(const gp_Vec& theDNa, const gp_Vec& theDNb, const gp_Vec& theDNab) const
  {
    const gp_Vec aUa = (theDNa - Unit * Unit.Dot(theDNa)) / Norm;
    const gp_Vec aUb = (theDNb - Unit * Unit.Dot(theDNb)) / Norm;
    const double aRa = Unit.Dot(theDNa), aRb = Unit.Dot(theDNb);
    const double aRab = aUb.Dot(theDNa) + Unit.Dot(theDNab);
    return -(theDNab - aUb * aRa - aUa * aRb - Unit * aRab) / Norm;
  }
};

//! The jet of the unit normal of theN; a degenerated theN (shorter than 1e-15) is taken as it is,
//! of norm 1: the callers replace it before by the normal of the surface's limits
//! (BlendFunc::ComputeNormal), and only its derivatives stay those of the cross product.
inline NormalJet UnitNormalOf(const gp_Vec& theN)
{
  const double aR = theN.Magnitude();
  NormalJet    aJet;
  aJet.Norm   = aR < 1.e-15 ? 1. : aR;
  aJet.Unit   = theN / aJet.Norm;
  aJet.Normal = -aJet.Unit;
  return aJet;
}

//! The plane of the circle of the ball through the contacts, from the directions theTo1 and theTo2
//! from its centre to them: their cross product made unit and turned to the side of theFallback.N
//! (the plane of the guide oriented as the choice of sides orients it, so that an arc turning past
//! pi is still the arc from the first contact to the second about it), with its derivatives in the
//! parameter of the walk from theD (the first derivatives of theTo1 and theTo2) and theDD (the
//! second; each array of two, or null); theFallback where the two directions are parallel.
struct CirclePlane
{
  gp_Vec N, DN, D2N;
};

inline CirclePlane CirclePlaneOf(const gp_Vec&      theTo1,
                                 const gp_Vec&      theTo2,
                                 const gp_Vec*      theD,
                                 const gp_Vec*      theDD,
                                 const CirclePlane& theFallback)
{
  const gp_Vec aM = theTo1.Crossed(theTo2);
  const double aR = aM.Magnitude();
  // parallel within 1e-9: an end of tangent faces, where the walk takes the plane of the guide
  if (aR < 1.e-9)
  {
    return theFallback;
  }
  // turned with the plane of the guide: the cross product points the other way past pi
  const double aSign = aM.Dot(theFallback.N) < 0. ? -1. : 1.;
  CirclePlane  aP;
  aP.N = aM * (aSign / aR);
  if (theD == nullptr)
  {
    return aP;
  }
  const gp_Vec aDM = (theD[0].Crossed(theTo2) + theTo1.Crossed(theD[1])) * aSign;
  const double aDR = aP.N.Dot(aDM);
  aP.DN            = (aDM - aP.N * aDR) / aR;
  if (theDD == nullptr)
  {
    return aP;
  }
  const gp_Vec aD2M =
    (theDD[0].Crossed(theTo2) + 2. * theD[0].Crossed(theD[1]) + theTo1.Crossed(theDD[1])) * aSign;
  const double aD2R = aP.DN.Dot(aDM) + aP.N.Dot(aD2M);
  aP.D2N            = (aD2M - aP.DN * aDR * 2. - aP.N * aD2R) / aR;
  return aP;
}
} // namespace BlendFunc_NormalJet

#endif // _BlendFunc_NormalJet_HeaderFile
