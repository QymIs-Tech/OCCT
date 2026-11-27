// Created on: 1993-12-02
// Created by: Jacques GOUSSARD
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

#include <Adaptor2d_Curve2d.hxx>
#include <BlendFunc.hxx>
#include <BlendFunc_ConstRadInv.hxx>
#include <BlendFunc_NormalJet.hxx>
#include <math_Matrix.hxx>
#include <Precision.hxx>

#define Eps 1.e-15

BlendFunc_ConstRadInv::BlendFunc_ConstRadInv(const occ::handle<Adaptor3d_Surface>& S1,
                                             const occ::handle<Adaptor3d_Surface>& S2,
                                             const occ::handle<Adaptor3d_Curve>&   C)
    : surf1(S1),
      surf2(S2),
      curv(C),
      ray1(0.0),
      ray2(0.0),
      choix(0),
      first(false)
{
}

void BlendFunc_ConstRadInv::Set(const double R, const int Choix)

{
  choix = Choix;
  switch (choix)
  {
    case 1:
    case 2: {
      ray1 = -R;
      ray2 = -R;
    }
    break;
    case 3:
    case 4: {
      ray1 = R;
      ray2 = -R;
    }
    break;
    case 5:
    case 6: {
      ray1 = R;
      ray2 = R;
    }
    break;
    case 7:
    case 8: {
      ray1 = -R;
      ray2 = R;
    }
    break;
    default:
      ray1 = ray2 = -R;
  }
}

void BlendFunc_ConstRadInv::Set(const bool OnFirst, const occ::handle<Adaptor2d_Curve2d>& C)
{
  first = OnFirst;
  csurf = C;
}

int BlendFunc_ConstRadInv::NbEquations() const
{
  return 4;
}

void BlendFunc_ConstRadInv::GetTolerance(math_Vector& Tolerance, const double Tol) const
{
  Tolerance(1) = csurf->Resolution(Tol);
  Tolerance(2) = curv->Resolution(Tol);
  if (first)
  {
    Tolerance(3) = surf2->UResolution(Tol);
    Tolerance(4) = surf2->VResolution(Tol);
  }
  else
  {
    Tolerance(3) = surf1->UResolution(Tol);
    Tolerance(4) = surf1->VResolution(Tol);
  }
}

void BlendFunc_ConstRadInv::GetBounds(math_Vector& InfBound, math_Vector& SupBound) const
{
  InfBound(1) = csurf->FirstParameter();
  InfBound(2) = curv->FirstParameter();
  SupBound(1) = csurf->LastParameter();
  SupBound(2) = curv->LastParameter();

  if (first)
  {
    InfBound(3) = surf2->FirstUParameter();
    InfBound(4) = surf2->FirstVParameter();
    SupBound(3) = surf2->LastUParameter();
    SupBound(4) = surf2->LastVParameter();
    if (!Precision::IsInfinite(InfBound(3)) && !Precision::IsInfinite(SupBound(3)))
    {
      double range = (SupBound(3) - InfBound(3));
      InfBound(3) -= range;
      SupBound(3) += range;
    }
    if (!Precision::IsInfinite(InfBound(4)) && !Precision::IsInfinite(SupBound(4)))
    {
      double range = (SupBound(4) - InfBound(4));
      InfBound(4) -= range;
      SupBound(4) += range;
    }
  }
  else
  {
    InfBound(3) = surf1->FirstUParameter();
    InfBound(4) = surf1->FirstVParameter();
    SupBound(3) = surf1->LastUParameter();
    SupBound(4) = surf1->LastVParameter();
    if (!Precision::IsInfinite(InfBound(3)) && !Precision::IsInfinite(SupBound(3)))
    {
      double range = (SupBound(3) - InfBound(3));
      InfBound(3) -= range;
      SupBound(3) += range;
    }
    if (!Precision::IsInfinite(InfBound(4)) && !Precision::IsInfinite(SupBound(4)))
    {
      double range = (SupBound(4) - InfBound(4));
      InfBound(4) -= range;
      SupBound(4) += range;
    }
  }
}

bool BlendFunc_ConstRadInv::IsSolution(const math_Vector& Sol, const double Tol)
{
  math_Vector valsol(1, 4);
  Value(Sol, valsol);
  return std::abs(valsol(1)) <= Tol
         && valsol(2) * valsol(2) + valsol(3) * valsol(3) + valsol(4) * valsol(4) <= Tol * Tol;
}

bool BlendFunc_ConstRadInv::Value(const math_Vector& X, math_Vector& F)
{
  gp_Pnt ptcur;
  gp_Vec d1cur;
  curv->D1(X(2), ptcur, d1cur);

  const gp_Vec nplan = d1cur.Normalized();
  const double theD  = -(nplan.XYZ().Dot(ptcur.XYZ()));

  const gp_Pnt2d pt2d(csurf->Value(X(1)));

  gp_Pnt pts1, pts2;
  gp_Vec d1u1, d1v1, d1u2, d1v2;
  if (first)
  {
    surf1->D1(pt2d.X(), pt2d.Y(), pts1, d1u1, d1v1);
    surf2->D1(X(3), X(4), pts2, d1u2, d1v2);
  }
  else
  {
    surf1->D1(X(3), X(4), pts1, d1u1, d1v1);
    surf2->D1(pt2d.X(), pt2d.Y(), pts2, d1u2, d1v2);
  }

  F(1) = (nplan.X() * (pts1.X() + pts2.X()) + nplan.Y() * (pts1.Y() + pts2.Y())
          + nplan.Z() * (pts1.Z() + pts2.Z()))
           / 2.
         + theD;

  gp_Vec ns1 = d1u1.Crossed(d1v1);
  if (ns1.Magnitude() < Eps)
  {
    if (first)
    {
      BlendFunc::ComputeNormal(surf1, pt2d, ns1);
    }
    else
    {
      gp_Pnt2d P(X(3), X(4));
      BlendFunc::ComputeNormal(surf1, P, ns1);
    }
  }

  gp_Vec ns2 = d1u2.Crossed(d1v2);
  if (ns2.Magnitude() < Eps)
  {
    if (!first)
    {
      BlendFunc::ComputeNormal(surf2, pt2d, ns2);
    }
    else
    {
      gp_Pnt2d P(X(3), X(4));
      BlendFunc::ComputeNormal(surf2, P, ns2);
    }
  }

  // the ball of radius R touching both surfaces, about the unit normals at the contacts
  gp_Vec resul;
  resul.SetLinearForm(ray1,
                      BlendFunc_NormalJet::UnitNormalOf(ns1).Normal,
                      -1.,
                      pts2.XYZ(),
                      pts1.XYZ());
  resul.Subtract(ray2 * BlendFunc_NormalJet::UnitNormalOf(ns2).Normal);
  F(2) = resul.X();
  F(3) = resul.Y();
  F(4) = resul.Z();

  return true;
}

bool BlendFunc_ConstRadInv::Derivatives(const math_Vector& X, math_Matrix& D)
{
  gp_Vec   d1u1, d1v1, d1u2, d1v2;
  gp_Vec   d2u1, d2v1, d2uv1, d2u2, d2v2, d2uv2;
  gp_Vec   d1cur, d2cur, temp;
  gp_Pnt   pts1, pts2, ptcur;
  gp_Pnt2d p2d;
  gp_Vec2d v2d;

  curv->D2(X(2), ptcur, d1cur, d2cur);
  const double normtgcur = d1cur.Magnitude();
  const gp_Vec nplan     = d1cur.Normalized();
  gp_Vec       dnplan;
  dnplan.SetLinearForm(-nplan.Dot(d2cur), nplan, d2cur);
  dnplan /= normtgcur;

  csurf->D1(X(1), p2d, v2d);
  if (first)
  {
    surf1->D2(p2d.X(), p2d.Y(), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
    surf2->D2(X(3), X(4), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
    temp.SetLinearForm(v2d.X(), d1u1, v2d.Y(), d1v1);
    D(1, 1) = nplan.Dot(temp) / 2.;
    D(1, 3) = nplan.Dot(d1u2) / 2.;
    D(1, 4) = nplan.Dot(d1v2) / 2.;
  }
  else
  {
    surf1->D2(X(3), X(4), pts1, d1u1, d1v1, d2u1, d2v1, d2uv1);
    surf2->D2(p2d.X(), p2d.Y(), pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
    temp.SetLinearForm(v2d.X(), d1u2, v2d.Y(), d1v2);
    D(1, 1) = nplan.Dot(temp) / 2.;
    D(1, 3) = nplan.Dot(d1u1) / 2.;
    D(1, 4) = nplan.Dot(d1v1) / 2.;
  }
  temp.SetXYZ(0.5 * (pts1.XYZ() + pts2.XYZ()) - ptcur.XYZ());
  D(1, 2) = dnplan.Dot(temp) - normtgcur;

  gp_Vec ns1 = d1u1.Crossed(d1v1);
  if (ns1.Magnitude() < Eps)
  {
    BlendFunc::ComputeNormal(surf1, first ? p2d : gp_Pnt2d(X(3), X(4)), ns1);
  }
  gp_Vec ns2 = d1u2.Crossed(d1v2);
  if (ns2.Magnitude() < Eps)
  {
    BlendFunc::ComputeNormal(surf2, first ? gp_Pnt2d(X(3), X(4)) : p2d, ns2);
  }
  const BlendFunc_NormalJet::NormalJet aN1 = BlendFunc_NormalJet::UnitNormalOf(ns1);
  const BlendFunc_NormalJet::NormalJet aN2 = BlendFunc_NormalJet::UnitNormalOf(ns2);

  // the derivatives of P1 + R n1 - P2 - R n2 in the parameters of each surface
  const gp_Vec aU1 = ray1 * aN1.Along(d2u1.Crossed(d1v1) + d1u1.Crossed(d2uv1)) + d1u1;
  const gp_Vec aV1 = ray1 * aN1.Along(d2uv1.Crossed(d1v1) + d1u1.Crossed(d2v1)) + d1v1;
  const gp_Vec aU2 = -ray2 * aN2.Along(d2u2.Crossed(d1v2) + d1u2.Crossed(d2uv2)) - d1u2;
  const gp_Vec aV2 = -ray2 * aN2.Along(d2uv2.Crossed(d1v2) + d1u2.Crossed(d2v2)) - d1v2;
  // along the curve on the surface its point is on, and on the other surface
  const gp_Vec aOnCurve    = first ? v2d.X() * aU1 + v2d.Y() * aV1 : v2d.X() * aU2 + v2d.Y() * aV2;
  const gp_Vec aU          = first ? aU2 : aU1;
  const gp_Vec aV          = first ? aV2 : aV1;
  const gp_Vec aColumns[4] = {aOnCurve, gp_Vec(0., 0., 0.), aU, aV};
  // the normals do not depend on the guide: the column of its parameter is zero
  for (int j = 0; j < 4; ++j)
  {
    D(2, j + 1) = aColumns[j].X();
    D(3, j + 1) = aColumns[j].Y();
    D(4, j + 1) = aColumns[j].Z();
  }
  return true;
}

bool BlendFunc_ConstRadInv::Values(const math_Vector& X, math_Vector& F, math_Matrix& D)
{
  return Value(X, F) && Derivatives(X, D);
}
