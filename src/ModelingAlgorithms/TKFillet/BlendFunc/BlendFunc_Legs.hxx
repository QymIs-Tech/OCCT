// Copyright (c) 2026 QymCAD
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.

#ifndef _BlendFunc_Legs_HeaderFile
#define _BlendFunc_Legs_HeaderFile

#include <BlendFunc_Chamfer.hxx>
#include <BlendFunc_SectionFamily.hxx>
#include <gp_Circ.hxx>

//! THE WALK OF A FILLET OF TWO LEGS: its lines of contact are those of a chamfer of two distances
//! (`BlendFunc_Chamfer` - the point on each face its own leg from the edge, in the plane of the
//! section), and its section is the arc stretched to them: a conic on the contact points and the
//! meeting of the tangents of the faces (`BlendFunc::LegsSpanOf`), of the weight of the arc of the
//! angle it turns - on faces at 90 deg a quarter of an ellipse of half-axes the legs - or of the
//! shoulder of a conic family. A curvature-continuous family has no section of two legs.
class BlendFunc_Legs : public BlendFunc_Chamfer
{
public:
  DEFINE_STANDARD_ALLOC

  Standard_EXPORT BlendFunc_Legs(const occ::handle<Adaptor3d_Surface>& S1,
                                 const occ::handle<Adaptor3d_Surface>& S2,
                                 const occ::handle<Adaptor3d_Curve>&   CG);

  using BlendFunc_Chamfer::Set;
  using BlendFunc_GenChamfer::Section;

  //! The parameter of the guide the next solution stands at.
  Standard_EXPORT void Set(const double Param) override;

  //! The legs for the side Choix: First on the first surface, Second on the second.
  Standard_EXPORT void Set(const double First, const double Second, const int Choix) override;

  //! The section family: the arc (stretched to the legs) or a conic of a shoulder.
  Standard_EXPORT void Set(const BlendFunc_SectionFamily& Family);

  //! A solution of the walk, the angle its section turns kept for the weights and the tolerances.
  Standard_EXPORT bool IsSolution(const math_Vector& Sol, const double Tol) override;

  Standard_EXPORT bool IsRational() const override;

  Standard_EXPORT double GetSectionSize() const override;

  Standard_EXPORT void GetMinimalWeight(NCollection_Array1<double>& Weigths) const override;

  Standard_EXPORT void GetShape(int& NbPoles, int& NbKnots, int& Degree, int& NbPoles2d) override;

  Standard_EXPORT void GetTolerance(const double BoundTol,
                                    const double SurfTol,
                                    const double AngleTol,
                                    math_Vector& Tol3d,
                                    math_Vector& Tol1D) const override;

  Standard_EXPORT void Mults(NCollection_Array1<int>& TMults) override;

  //! The section at a point of the walk.
  Standard_EXPORT void Section(const Blend_Point&            P,
                               NCollection_Array1<gp_Pnt>&   Poles,
                               NCollection_Array1<gp_Pnt2d>& Poles2d,
                               NCollection_Array1<double>&   Weigths) override;

  //! The section with its derivatives along the spine; false at a point of tangency.
  Standard_EXPORT bool Section(const Blend_Point&            P,
                               NCollection_Array1<gp_Pnt>&   Poles,
                               NCollection_Array1<gp_Vec>&   DPoles,
                               NCollection_Array1<gp_Pnt2d>& Poles2d,
                               NCollection_Array1<gp_Vec2d>& DPoles2d,
                               NCollection_Array1<double>&   Weigths,
                               NCollection_Array1<double>&   DWeigths) override;

  //! The circle a section of the simulation of a fillet is kept as: through the two contact points
  //! and tangent to the first face there, its arc from the first to the second (Pdeb, Pfin).
  Standard_EXPORT void Section(const double Param,
                               const double U1,
                               const double V1,
                               const double U2,
                               const double V2,
                               double&      Pdeb,
                               double&      Pfin,
                               gp_Circ&     C);

private:
  //! Where the section of the solution X at the parameter Param of the guide touches its faces, its
  //! points and tangents as the chamfer last computed them, to the order asked (0 or 1).
  BlendFunc_LegsContacts ContactsOf(const math_Vector& X,
                                    const double       Param,
                                    const int          Order) const;

  //! Where the section at P touches its faces, to the order asked (0 or 1); false at a point of
  //! tangency asked to order 1.
  bool ContactsAt(const Blend_Point& P, const int Order, BlendFunc_LegsContacts& C);

  BlendFunc_SectionFamily myFamily;
  double                  myParam   = 0.0;
  double                  myLongest = 0.0;
  double                  myMaxAng  = 0.0;
  double                  myMinAng  = M_PI;
};

#endif // _BlendFunc_Legs_HeaderFile
