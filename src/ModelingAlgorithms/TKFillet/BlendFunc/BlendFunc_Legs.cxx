// Copyright (c) 2026 QymCAD
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#include <BlendFunc_Legs.hxx>

#include <Adaptor3d_Curve.hxx>
#include <Adaptor3d_Surface.hxx>
#include <Blend_Point.hxx>
#include <BlendFunc.hxx>
#include <ElCLib.hxx>
#include <GeomFill.hxx>
#include <Precision.hxx>
#include <Standard_DomainError.hxx>
#include <gp_Ax2.hxx>
#include <math_Matrix.hxx>

#include <algorithm>
#include <cmath>

//=================================================================================================

BlendFunc_Legs::BlendFunc_Legs(const occ::handle<Adaptor3d_Surface>& S1,
                               const occ::handle<Adaptor3d_Surface>& S2,
                               const occ::handle<Adaptor3d_Curve>&   CG)
    : BlendFunc_Chamfer(S1, S2, CG)
{
  myFamily.TwoLegs = true;
}

//=================================================================================================

void BlendFunc_Legs::Set(const double Param)
{
  myParam = Param;
  BlendFunc_Chamfer::Set(Param);
}

//=================================================================================================

void BlendFunc_Legs::Set(const double First, const double Second, const int Choix)
{
  BlendFunc_Chamfer::Set(First, Second, Choix);
  myLongest = std::max(First, Second);
}

//=================================================================================================

void BlendFunc_Legs::Set(const BlendFunc_SectionFamily& Family)
{
  if (Family.Kind == BlendFunc_CurvatureContinuousSection)
  {
    throw Standard_DomainError("BlendFunc_Legs: a curvature-continuous section has no two legs");
  }
  myFamily         = Family;
  myFamily.TwoLegs = true;
}

//=================================================================================================

BlendFunc_LegsContacts BlendFunc_Legs::ContactsOf(const math_Vector& X,
                                                  const double       Param,
                                                  const int          Order) const
{
  BlendFunc_LegsContacts C;
  C.Order = Order;
  C.P1    = PointOnS1();
  C.P2    = PointOnS2();
  gp_Pnt guide;
  gp_Vec d1, d2;
  curv->D2(Param, guide, d1, d2);
  const double length = d1.Magnitude();
  C.Plane             = d1 / length;
  // the derivative of the unit tangent of the guide: its second derivative across it, over its
  // speed
  C.DPlane = (d2 - (d2 * C.Plane) * C.Plane) / length;
  if (Order < 1)
  {
    BlendFunc::ComputeNormal(surf1, gp_Pnt2d(X(1), X(2)), C.N1);
    BlendFunc::ComputeNormal(surf2, gp_Pnt2d(X(3), X(4)), C.N2);
    return C;
  }
  gp_Vec dnu, dnv;
  BlendFunc::ComputeDNormal(surf1, gp_Pnt2d(X(1), X(2)), C.N1, dnu, dnv);
  C.DN1 = Tangent2dOnS1().X() * dnu + Tangent2dOnS1().Y() * dnv;
  BlendFunc::ComputeDNormal(surf2, gp_Pnt2d(X(3), X(4)), C.N2, dnu, dnv);
  C.DN2 = Tangent2dOnS2().X() * dnu + Tangent2dOnS2().Y() * dnv;
  C.DP1 = TangentOnS1();
  C.DP2 = TangentOnS2();
  return C;
}

//=================================================================================================

bool BlendFunc_Legs::ContactsAt(const Blend_Point& P, const int Order, BlendFunc_LegsContacts& C)
{
  math_Vector X(1, 4), F(1, 4);
  P.ParametersOnS1(X(1), X(2));
  P.ParametersOnS2(X(3), X(4));
  Set(P.Parameter());
  if (Order >= 1)
  {
    math_Matrix D(1, 4, 1, 4);
    Values(X, F, D);
    BlendFunc_Chamfer::IsSolution(X, tol);
    if (IsTangencyPoint())
    {
      return false;
    }
  }
  else
  {
    Value(X, F);
  }
  C = ContactsOf(X, P.Parameter(), Order);
  return true;
}

//=================================================================================================

bool BlendFunc_Legs::IsSolution(const math_Vector& Sol, const double Tol)
{
  if (!BlendFunc_Chamfer::IsSolution(Sol, Tol))
  {
    return false;
  }
  // the angle the section turns: twice that whose cosine is the weight of its one span
  const BlendFunc_CircleSpan arc   = BlendFunc::LegsSpanOf(ContactsOf(Sol, myParam, 0));
  const double               angle = 2.0 * std::acos(std::min(1.0, std::max(-1.0, arc.Weight)));
  myMaxAng                         = std::max(myMaxAng, angle);
  myMinAng                         = std::min(myMinAng, angle);
  return true;
}

//=================================================================================================

bool BlendFunc_Legs::IsRational() const
{
  return true;
}

//=================================================================================================

double BlendFunc_Legs::GetSectionSize() const
{
  return myMaxAng * myLongest;
}

//=================================================================================================

void BlendFunc_Legs::GetMinimalWeight(NCollection_Array1<double>& Weigths) const
{
  BlendFunc::FamilyMinimalWeights(myFamily, myMaxAng, Weigths);
}

//=================================================================================================

void BlendFunc_Legs::GetShape(int& NbPoles, int& NbKnots, int& Degree, int& NbPoles2d)
{
  Convert_ParameterisationType conv;
  BlendFunc::FamilyShape(myFamily, NbPoles, NbKnots, Degree, conv);
  NbPoles2d = 2;
}

//=================================================================================================

void BlendFunc_Legs::GetTolerance(const double BoundTol,
                                  const double SurfTol,
                                  const double AngleTol,
                                  math_Vector& Tol3d,
                                  math_Vector& Tol1d) const
{
  const int    low = Tol3d.Lower(), up = Tol3d.Upper();
  const double Tol =
    GeomFill::GetTolerance(Convert_TgtThetaOver2_1, myMinAng, myLongest, AngleTol, SurfTol);
  Tol1d.Init(SurfTol);
  Tol3d.Init(SurfTol);
  Tol3d(low + 1) = std::min(Tol, SurfTol);
  Tol3d(low) = Tol3d(up) = std::min(Tol, BoundTol);
}

//=================================================================================================

void BlendFunc_Legs::Mults(NCollection_Array1<int>& TMults)
{
  BlendFunc::FamilyMults(myFamily, TMults);
}

//=================================================================================================

void BlendFunc_Legs::Section(const Blend_Point&            P,
                             NCollection_Array1<gp_Pnt>&   Poles,
                             NCollection_Array1<gp_Pnt2d>& Poles2d,
                             NCollection_Array1<double>&   Weigths)
{
  BlendFunc_LegsContacts C;
  ContactsAt(P, 0, C);
  double u1, v1, u2, v2;
  P.ParametersOnS1(u1, v1);
  P.ParametersOnS2(u2, v2);
  Poles2d(Poles2d.Lower()).SetCoord(u1, v1);
  Poles2d(Poles2d.Upper()).SetCoord(u2, v2);
  BlendFunc::FamilySection(myFamily,
                           BlendFunc::LegsSpanOf(C),
                           Poles,
                           Weigths,
                           nullptr,
                           nullptr,
                           nullptr,
                           nullptr,
                           nullptr);
}

//=================================================================================================

bool BlendFunc_Legs::Section(const Blend_Point&            P,
                             NCollection_Array1<gp_Pnt>&   Poles,
                             NCollection_Array1<gp_Vec>&   DPoles,
                             NCollection_Array1<gp_Pnt2d>& Poles2d,
                             NCollection_Array1<gp_Vec2d>& DPoles2d,
                             NCollection_Array1<double>&   Weigths,
                             NCollection_Array1<double>&   DWeigths)
{
  BlendFunc_LegsContacts C;
  double                 u1, v1, u2, v2;
  P.ParametersOnS1(u1, v1);
  P.ParametersOnS2(u2, v2);
  Poles2d(Poles2d.Lower()).SetCoord(u1, v1);
  Poles2d(Poles2d.Upper()).SetCoord(u2, v2);
  if (!ContactsAt(P, 1, C))
  {
    Section(P, Poles, Poles2d, Weigths);
    return false;
  }
  DPoles2d(DPoles2d.Lower()).SetCoord(Tangent2dOnS1().X(), Tangent2dOnS1().Y());
  DPoles2d(DPoles2d.Upper()).SetCoord(Tangent2dOnS2().X(), Tangent2dOnS2().Y());
  BlendFunc::FamilySection(myFamily,
                           BlendFunc::LegsSpanOf(C),
                           Poles,
                           Weigths,
                           &DPoles,
                           &DWeigths,
                           nullptr,
                           nullptr,
                           nullptr);
  return true;
}

//=================================================================================================

void BlendFunc_Legs::Section(const double Param,
                             const double U1,
                             const double V1,
                             const double U2,
                             const double V2,
                             double&      Pdeb,
                             double&      Pfin,
                             gp_Circ&     C)
{
  math_Vector X(1, 4), F(1, 4);
  X(1) = U1;
  X(2) = V1;
  X(3) = U2;
  X(4) = V2;
  Set(Param);
  Value(X, F);
  const BlendFunc_LegsContacts c = ContactsOf(X, Param, 0);
  const gp_Vec                 d(c.P1, c.P2);
  // the normal of the first face laid in the plane of the section: the centre stands along it,
  // as far from P1 as from P2
  gp_Vec       n     = c.N1 - (c.N1 * c.Plane) * c.Plane;
  const double along = n.Magnitude() > Precision::Confusion() ? n.Normalized() * d : 0.0;
  gp_Pnt       centre;
  double       radius;
  if (std::abs(along) > Precision::Confusion())
  {
    n.Normalize();
    const double s = d.SquareMagnitude() / (2.0 * along);
    centre         = c.P1.Translated(s * n);
    radius         = std::abs(s);
  }
  else
  {
    centre = gp_Pnt(0.5 * (c.P1.XYZ() + c.P2.XYZ()));
    radius = 0.5 * d.Magnitude();
  }
  gp_Dir axis(c.Plane);
  gp_Vec from(centre, c.P1);
  if (from.Magnitude() <= Precision::Confusion())
  {
    from = d;
  }
  C    = gp_Circ(gp_Ax2(centre, axis, gp_Dir(from)), std::max(radius, Precision::Confusion()));
  Pdeb = 0.0;
  Pfin = ElCLib::Parameter(C, c.P2);
  // the arc of the section is the shorter way from P1 to P2
  if (Pfin > M_PI)
  {
    C    = gp_Circ(gp_Ax2(centre, axis.Reversed(), gp_Dir(from)), C.Radius());
    Pfin = ElCLib::Parameter(C, c.P2);
  }
}
