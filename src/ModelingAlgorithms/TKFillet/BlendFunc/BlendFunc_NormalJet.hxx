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

//! THE NORMAL OF A CONTACT OF THE BALL, shared by the function of a constant radius and its
//! inverse: the unit normal of a surface and its first and second derivatives, from the cross
//! product of the first derivatives of the surface and the derivatives of that product.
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

} // namespace BlendFunc_NormalJet

#endif // _BlendFunc_NormalJet_HeaderFile
