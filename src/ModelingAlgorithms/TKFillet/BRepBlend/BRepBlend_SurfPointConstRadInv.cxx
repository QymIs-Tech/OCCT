// Created on: 1997-02-12
// Created by: Laurent BOURESCHE
// Copyright (c) 1997-1999 Matra Datavision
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

#include <BRepBlend_SurfPointConstRadInv.hxx>
#include <BlendFunc_NormalJet.hxx>
#include <gp_Pnt.hxx>
#include <math_Matrix.hxx>

//=================================================================================================

BRepBlend_SurfPointConstRadInv::BRepBlend_SurfPointConstRadInv(
  const occ::handle<Adaptor3d_Surface>& S,
  const occ::handle<Adaptor3d_Curve>&   C)
    : surf(S),
      curv(C),
      ray(0.0),
      choix(0)
{
}

//=================================================================================================

void BRepBlend_SurfPointConstRadInv::Set(const double R, const int Choix)
{
  choix = Choix;
  switch (choix)
  {
    case 1:
    case 2: {
      ray = -std::abs(R);
    }
    break;
    case 3:
    case 4: {
      ray = std::abs(R);
    }
    break;
    default: {
      ray = -std::abs(R);
    }
  }
}

//=================================================================================================

int BRepBlend_SurfPointConstRadInv::NbEquations() const
{
  return 3;
}

//=================================================================================================

bool BRepBlend_SurfPointConstRadInv::Value(const math_Vector& X, math_Vector& F)
{
  math_Matrix D(1, 3, 1, 3);
  return Values(X, F, D);
}

//=================================================================================================

bool BRepBlend_SurfPointConstRadInv::Derivatives(const math_Vector& X, math_Matrix& D)
{
  math_Vector F(1, 3);
  return Values(X, F, D);
}

//=================================================================================================

bool BRepBlend_SurfPointConstRadInv::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  // the ball of the function on a surface and an edge (BRepBlend_SurfRstConstRad) at the end of the
  // edge: X = (t on the guide, u, v on the surface), the point of the edge fixed; only the plane of
  // the middle of the contacts depends on t
  gp_Pnt ptcur;
  gp_Vec d1cur, d2cur;
  curv->D2(X(1), ptcur, d1cur, d2cur);
  const double normd1cur = d1cur.Magnitude();
  const gp_Vec nplan     = d1cur / normd1cur;
  const double theD      = -(nplan.XYZ().Dot(ptcur.XYZ()));
  gp_Vec       dnplan;
  dnplan.SetLinearForm(-nplan.Dot(d2cur), nplan, d2cur);
  dnplan /= normd1cur;
  const double dtheD = -nplan.XYZ().Dot(d1cur.XYZ()) - dnplan.XYZ().Dot(ptcur.XYZ());

  gp_Pnt pts;
  gp_Vec d1u, d1v, d2u, d2v, duv;
  surf->D2(X(2), X(3), pts, d1u, d1v, d2u, d2v, duv);
  const BlendFunc_NormalJet::NormalJet aJet = BlendFunc_NormalJet::UnitNormalOf(d1u.Crossed(d1v));
  const gp_Vec aCu     = d1u + aJet.Along(d2u.Crossed(d1v) + d1u.Crossed(duv)) * ray;
  const gp_Vec aCv     = d1v + aJet.Along(duv.Crossed(d1v) + d1u.Crossed(d2v)) * ray;
  const gp_Pnt aCentre = pts.Translated(aJet.Normal * ray);
  const gp_Vec V(point, aCentre);
  // a degenerated tangent taken as it is, of norm 1, as the function itself takes it
  const double aT  = tangent.Magnitude();
  const gp_Vec aTu = tangent / (aT < 1.e-15 ? 1. : aT);

  const gp_XYZ aMid = 0.5 * (pts.XYZ() + point.XYZ());
  F(1)              = nplan.XYZ().Dot(aMid) + theD;
  F(2)              = V.SquareMagnitude() - ray * ray;
  F(3)              = V.Dot(aTu);
  D(1, 1)           = dnplan.XYZ().Dot(aMid) + dtheD;
  D(1, 2)           = 0.5 * nplan.Dot(d1u);
  D(1, 3)           = 0.5 * nplan.Dot(d1v);
  D(2, 1)           = 0.;
  D(2, 2)           = 2. * V.Dot(aCu);
  D(2, 3)           = 2. * V.Dot(aCv);
  D(3, 1)           = 0.;
  D(3, 2)           = aCu.Dot(aTu);
  D(3, 3)           = aCv.Dot(aTu);
  return true;
}

//=================================================================================================

void BRepBlend_SurfPointConstRadInv::Set(const gp_Pnt& P)
{
  point = P;
}

//=================================================================================================

void BRepBlend_SurfPointConstRadInv::SetTangent(const gp_Vec& theTangent)
{
  tangent = theTangent;
}

//=================================================================================================

void BRepBlend_SurfPointConstRadInv::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = curv->Resolution(Tol);
  Tolerance(2) = surf->UResolution(Tol);
  Tolerance(3) = surf->VResolution(Tol);
}

//=================================================================================================

void BRepBlend_SurfPointConstRadInv::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = curv->FirstParameter();
  SupBound(1) = curv->LastParameter();
  InfBound(2) = surf->FirstUParameter();
  SupBound(2) = surf->LastUParameter();
  InfBound(3) = surf->FirstVParameter();
  SupBound(3) = surf->LastVParameter();
}

//=================================================================================================

bool BRepBlend_SurfPointConstRadInv::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 3);
  Value(Sol, valsol);
  return std::abs(valsol(1)) <= Tol && std::abs(valsol(2)) <= 2 * Tol * std::abs(ray)
         && std::abs(valsol(3)) <= Tol;
}
