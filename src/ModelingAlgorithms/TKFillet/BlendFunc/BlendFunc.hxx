// Created on: 1993-12-03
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

#ifndef _BlendFunc_HeaderFile
#define _BlendFunc_HeaderFile

#include <Adaptor3d_Surface.hxx>
#include <BlendFunc_SectionFamily.hxx>
#include <BlendFunc_SectionShape.hxx>
#include <Convert_ParameterisationType.hxx>
#include <NCollection_Array1.hxx>
#include <Standard_Integer.hxx>
#include <GeomAbs_Shape.hxx>

class gp_Pnt2d;
class gp_Vec;

//! This package provides a set of generic functions, that can
//! instantiated to compute blendings between two surfaces
//! (Constant radius, Evolutive radius, Ruled surface).
class BlendFunc
{
public:
  DEFINE_STANDARD_ALLOC

  Standard_EXPORT static void GetShape(const BlendFunc_SectionShape  SectShape,
                                       const double                  MaxAng,
                                       int&                          NbPoles,
                                       int&                          NbKnots,
                                       int&                          Degree,
                                       Convert_ParameterisationType& TypeConv);

  Standard_EXPORT static void Knots(const BlendFunc_SectionShape SectShape,
                                    NCollection_Array1<double>&  TKnots);

  Standard_EXPORT static void Mults(const BlendFunc_SectionShape SectShape,
                                    NCollection_Array1<int>&     TMults);

  Standard_EXPORT static void GetMinimalWeights(const BlendFunc_SectionShape       SectShape,
                                                const Convert_ParameterisationType TConv,
                                                const double                       AngleMin,
                                                const double                       AngleMax,
                                                NCollection_Array1<double>&        Weigths);

  //! The shape of a section of the family `Family` other than the circle: its poles, knots and
  //! degree (one span: 3 poles of degree 2 for a conic, 5 of degree 4 for a curvature-continuous
  //! section) and the conversion of the arc it is laid over.
  Standard_EXPORT static void FamilyShape(const BlendFunc_SectionFamily& Family,
                                          int&                           NbPoles,
                                          int&                           NbKnots,
                                          int&                           Degree,
                                          Convert_ParameterisationType&  TypeConv);

  //! The multiplicities of the one span of a section of the family `Family`.
  Standard_EXPORT static void FamilyMults(const BlendFunc_SectionFamily& Family,
                                          NCollection_Array1<int>&       TMults);

  //! The smallest weights of a section of the family `Family`, the faces at most `AngleMax` apart.
  Standard_EXPORT static void FamilyMinimalWeights(const BlendFunc_SectionFamily& Family,
                                                   const double                   AngleMax,
                                                   NCollection_Array1<double>&    Weights);

  //! The arc of one span in `Poles` and `Weights` (and their first and second derivatives where
  //! given, both of an order) as the span a section family is laid over.
  Standard_EXPORT static BlendFunc_CircleSpan CircleSpanOf(
    const NCollection_Array1<gp_Pnt>& Poles,
    const NCollection_Array1<double>& Weights,
    const NCollection_Array1<gp_Vec>* DPoles,
    const NCollection_Array1<double>* DWeights,
    const NCollection_Array1<gp_Vec>* D2Poles,
    const NCollection_Array1<double>* D2Weights);

  //! The poles and weights of the section of the family `Family` laid over the arc `Arc`, and their
  //! derivatives to the order of `Arc`: a conic keeps the poles of the arc with its own middle
  //! weight; a curvature-continuous section puts a pole a share `Leg` of each tangent from its
  //! contact point and weights its middle so its shoulder is the arc's.
  Standard_EXPORT static void FamilySection(const BlendFunc_SectionFamily&   Family,
                                            const BlendFunc_CircleSpan&      Arc,
                                            NCollection_Array1<gp_Pnt>&      Poles,
                                            NCollection_Array1<double>&      Weights,
                                            NCollection_Array1<gp_Vec>*      DPoles,
                                            NCollection_Array1<double>*      DWeights,
                                            NCollection_Array1<gp_Vec>*      D2Poles,
                                            NCollection_Array1<double>*      D2Weights,
                                            const BlendFunc_SectionContacts* Contacts = nullptr);

  //! THE SECTION OF A FILLET OF THE FAMILY `Family`, as `GeomFill::GetCircle` lays the arc: the arc
  //! itself for the circle, in the conversion `TConv`; any other family laid over the arc of one
  //! span
  //! (`FamilySection`). The one door every function of a fillet lays its section through.
  Standard_EXPORT static void SectionOf(const BlendFunc_SectionFamily&     Family,
                                        const Convert_ParameterisationType TConv,
                                        const gp_Vec&                      ns1,
                                        const gp_Vec&                      ns2,
                                        const gp_Vec&                      nplan,
                                        const gp_Pnt&                      pt1,
                                        const gp_Pnt&                      pt2,
                                        const double                       Rayon,
                                        const gp_Pnt&                      Center,
                                        NCollection_Array1<gp_Pnt>&        Poles,
                                        NCollection_Array1<double>&        Weights,
                                        const BlendFunc_SectionContacts*   Contacts = nullptr);

  //! The section and its first derivatives (as the first-order `GeomFill::GetCircle`).
  Standard_EXPORT static bool SectionOf(const BlendFunc_SectionFamily&     Family,
                                        const Convert_ParameterisationType TConv,
                                        const gp_Vec&                      ns1,
                                        const gp_Vec&                      ns2,
                                        const gp_Vec&                      dn1w,
                                        const gp_Vec&                      dn2w,
                                        const gp_Vec&                      nplan,
                                        const gp_Vec&                      dnplan,
                                        const gp_Pnt&                      pts1,
                                        const gp_Pnt&                      pts2,
                                        const gp_Vec&                      tang1,
                                        const gp_Vec&                      tang2,
                                        const double                       Rayon,
                                        const double                       DRayon,
                                        const gp_Pnt&                      Center,
                                        const gp_Vec&                      DCenter,
                                        NCollection_Array1<gp_Pnt>&        Poles,
                                        NCollection_Array1<gp_Vec>&        DPoles,
                                        NCollection_Array1<double>&        Weights,
                                        NCollection_Array1<double>&        DWeights,
                                        const BlendFunc_SectionContacts*   Contacts = nullptr);

  //! The section and its first and second derivatives (as the second-order `GeomFill::GetCircle`).
  Standard_EXPORT static bool SectionOf(const BlendFunc_SectionFamily&     Family,
                                        const Convert_ParameterisationType TConv,
                                        const gp_Vec&                      ns1,
                                        const gp_Vec&                      ns2,
                                        const gp_Vec&                      dn1w,
                                        const gp_Vec&                      dn2w,
                                        const gp_Vec&                      d2n1w,
                                        const gp_Vec&                      d2n2w,
                                        const gp_Vec&                      nplan,
                                        const gp_Vec&                      dnplan,
                                        const gp_Vec&                      d2nplan,
                                        const gp_Pnt&                      pts1,
                                        const gp_Pnt&                      pts2,
                                        const gp_Vec&                      tang1,
                                        const gp_Vec&                      tang2,
                                        const gp_Vec&                      Dtang1,
                                        const gp_Vec&                      Dtang2,
                                        const double                       Rayon,
                                        const double                       DRayon,
                                        const double                       D2Rayon,
                                        const gp_Pnt&                      Center,
                                        const gp_Vec&                      DCenter,
                                        const gp_Vec&                      D2Center,
                                        NCollection_Array1<gp_Pnt>&        Poles,
                                        NCollection_Array1<gp_Vec>&        DPoles,
                                        NCollection_Array1<gp_Vec>&        D2Poles,
                                        NCollection_Array1<double>&        Weights,
                                        NCollection_Array1<double>&        DWeights,
                                        NCollection_Array1<double>&        D2Weights,
                                        const BlendFunc_SectionContacts*   Contacts = nullptr);

  //! Used to obtain the next level of continuity.
  Standard_EXPORT static GeomAbs_Shape NextShape(const GeomAbs_Shape S);

  Standard_EXPORT static bool ComputeNormal(const occ::handle<Adaptor3d_Surface>& Surf,
                                            const gp_Pnt2d&                       p2d,
                                            gp_Vec&                               Normal);

  Standard_EXPORT static bool ComputeDNormal(const occ::handle<Adaptor3d_Surface>& Surf,
                                             const gp_Pnt2d&                       p2d,
                                             gp_Vec&                               Normal,
                                             gp_Vec&                               DNu,
                                             gp_Vec&                               DNv);
};

#endif // _BlendFunc_HeaderFile
