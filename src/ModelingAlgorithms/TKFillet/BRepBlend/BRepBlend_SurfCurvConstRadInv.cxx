// Created on: 1997-02-21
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

#include <Adaptor2d_Curve2d.hxx>
#include <BRepBlend_SurfCurvConstRadInv.hxx>
#include <BlendFunc_NormalJet.hxx>
#include <math_Matrix.hxx>

//=================================================================================================

BRepBlend_SurfCurvConstRadInv::BRepBlend_SurfCurvConstRadInv(
  const occ::handle<Adaptor3d_Surface>& S,
  const occ::handle<Adaptor3d_Curve>&   C,
  const occ::handle<Adaptor3d_Curve>&   Cg)
    : surf(S),
      curv(C),
      guide(Cg),
      ray(0.0),
      choix(0)
{
}

//=================================================================================================

void BRepBlend_SurfCurvConstRadInv::Set(const double R, const int Choix)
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

int BRepBlend_SurfCurvConstRadInv::NbEquations() const
{
  return 3;
}

//=================================================================================================

bool BRepBlend_SurfCurvConstRadInv::Value(const math_Vector& X, math_Vector& F)
{
  math_Matrix D(1, 3, 1, 3);
  return Values(X, F, D);
}

//=================================================================================================

bool BRepBlend_SurfCurvConstRadInv::Derivatives(const math_Vector& X, math_Matrix& D)
{
  math_Vector F(1, 3);
  return Values(X, F, D);
}

//=================================================================================================

bool BRepBlend_SurfCurvConstRadInv::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  // the ball of the function on a surface and an edge (BRepBlend_SurfRstConstRad) where its contact
  // on the surface reaches an arc of it: X = (t on the guide, w on the edge, wr on the arc); only
  // the plane of the middle of the contacts depends on t
  gp_Pnt ptgui;
  gp_Vec d1gui, d2gui;
  guide->D2(X(1), ptgui, d1gui, d2gui);
  const double normd1gui = d1gui.Magnitude();
  const gp_Vec nplan     = d1gui / normd1gui;
  const double theD      = -(nplan.XYZ().Dot(ptgui.XYZ()));
  gp_Vec       dnplan;
  dnplan.SetLinearForm(-nplan.Dot(d2gui), nplan, d2gui);
  dnplan /= normd1gui;
  const double dtheD = -nplan.XYZ().Dot(d1gui.XYZ()) - dnplan.XYZ().Dot(ptgui.XYZ());

  gp_Pnt ptcur;
  gp_Vec T, K;
  curv->D2(X(2), ptcur, T, K);
  const double aT  = T.Magnitude();
  const double aTN = aT < 1.e-15 ? 1. : aT;
  const gp_Vec aTu = T / aTN;

  gp_Pnt2d p2drst;
  gp_Vec2d d1rst;
  rst->D1(X(3), p2drst, d1rst);
  gp_Pnt pts;
  gp_Vec d1u, d1v, d2u, d2v, duv;
  surf->D2(p2drst.X(), p2drst.Y(), pts, d1u, d1v, d2u, d2v, duv);
  const BlendFunc_NormalJet::NormalJet aJet = BlendFunc_NormalJet::UnitNormalOf(d1u.Crossed(d1v));
  const gp_Vec                         aPw  = d1rst.X() * d1u + d1rst.Y() * d1v;
  const gp_Vec                         aNu  = d2u.Crossed(d1v) + d1u.Crossed(duv);
  const gp_Vec                         aNv  = duv.Crossed(d1v) + d1u.Crossed(d2v);
  const gp_Vec                         aNw  = aJet.Along(d1rst.X() * aNu + d1rst.Y() * aNv);
  const gp_Pnt                         aCentre = pts.Translated(aJet.Normal * ray);
  const gp_Vec                         aCw     = aPw + aNw * ray;
  const gp_Vec                         V(ptcur, aCentre);

  const gp_XYZ aMid = 0.5 * (pts.XYZ() + ptcur.XYZ());
  F(1)              = nplan.XYZ().Dot(aMid) + theD;
  F(2)              = V.SquareMagnitude() - ray * ray;
  F(3)              = V.Dot(aTu);
  D(1, 1)           = dnplan.XYZ().Dot(aMid) + dtheD;
  D(1, 2)           = 0.5 * nplan.Dot(T);
  D(1, 3)           = 0.5 * nplan.Dot(aPw);
  D(2, 1)           = 0.;
  D(2, 2)           = -2. * V.Dot(T);
  D(2, 3)           = 2. * V.Dot(aCw);
  D(3, 1)           = 0.;
  D(3, 2)           = -aTN + V.Dot(K - aTu * aTu.Dot(K)) / aTN;
  D(3, 3)           = aCw.Dot(aTu);
  return true;
}

//=================================================================================================

void BRepBlend_SurfCurvConstRadInv::Set(const occ::handle<Adaptor2d_Curve2d>& Rst)
{
  rst = Rst;
}

//=================================================================================================

void BRepBlend_SurfCurvConstRadInv::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = guide->Resolution(Tol);
  Tolerance(2) = curv->Resolution(Tol);
  double ru, rv;
  ru           = surf->UResolution(Tol);
  rv           = surf->VResolution(Tol);
  Tolerance(3) = rst->Resolution(std::min(ru, rv));
}

//=================================================================================================

void BRepBlend_SurfCurvConstRadInv::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = guide->FirstParameter();
  SupBound(1) = guide->LastParameter();
  InfBound(2) = curv->FirstParameter();
  SupBound(2) = curv->LastParameter();
  InfBound(3) = rst->FirstParameter();
  SupBound(3) = rst->LastParameter();
}

//=================================================================================================

bool BRepBlend_SurfCurvConstRadInv::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 3);
  Value(Sol, valsol);
  return std::abs(valsol(1)) <= Tol && std::abs(valsol(2)) <= 2 * Tol * std::abs(ray)
         && std::abs(valsol(3)) <= Tol;
}
