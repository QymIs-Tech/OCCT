// Created on: 1995-07-18
// Created by: Modelistation
// Copyright (c) 1995-1999 Matra Datavision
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

#ifndef _Extrema_GenExtPS_HeaderFile
#define _Extrema_GenExtPS_HeaderFile

#include <Bnd_Sphere.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_HArray1.hxx>
#include <NCollection_UBTreeFiller.hxx>
#include <NCollection_Handle.hxx>
#include <Extrema_FuncPSNorm.hxx>
#include <Extrema_ExtFlag.hxx>
#include <Extrema_ExtAlgo.hxx>
#include <gp_Pnt.hxx>
#include <gp_XY.hxx>

#include <vector>

class Adaptor3d_Surface;

//! It calculates all the extremum distances
//! between a point and a surface.
//! These distances can be minimum or maximum.
class Extrema_GenExtPS
{
public:
  DEFINE_STANDARD_ALLOC

  //! Empty constructor.
  Standard_EXPORT Extrema_GenExtPS();

  //! Destructor.
  Standard_EXPORT ~Extrema_GenExtPS();

  //! It calculates all the distances.
  //! The function F(u,v)=distance(P,S(u,v)) has an
  //! extremum when gradient(F)=0. The algorithm searches
  //! all the zeros inside the definition ranges of the
  //! surface.
  //! NbU and NbV are used to locate the close points
  //! to find the zeros. They must be great enough
  //! such that if there is N extrema, there will
  //! be N extrema between P and the grid.
  //! TolU et TolV are used to determine the conditions
  //! to stop the iterations; at the iteration number n:
  //! (Un - Un-1) < TolU and (Vn - Vn-1) < TolV .
  Standard_EXPORT Extrema_GenExtPS(const gp_Pnt&            P,
                                   const Adaptor3d_Surface& S,
                                   const int                NbU,
                                   const int                NbV,
                                   const double             TolU,
                                   const double             TolV,
                                   const Extrema_ExtFlag    F = Extrema_ExtFlag_MINMAX,
                                   const Extrema_ExtAlgo    A = Extrema_ExtAlgo_Grad);

  //! It calculates all the distances.
  //! The function F(u,v)=distance(P,S(u,v)) has an
  //! extremum when gradient(F)=0. The algorithm searches
  //! all the zeros inside the definition ranges of the
  //! surface.
  //! NbU and NbV are used to locate the close points
  //! to find the zeros. They must be great enough
  //! such that if there is N extrema, there will
  //! be N extrema between P and the grid.
  //! TolU et TolV are used to determine the conditions
  //! to stop the iterations; at the iteration number n:
  //! (Un - Un-1) < TolU and (Vn - Vn-1) < TolV .
  Standard_EXPORT Extrema_GenExtPS(const gp_Pnt&            P,
                                   const Adaptor3d_Surface& S,
                                   const int                NbU,
                                   const int                NbV,
                                   const double             Umin,
                                   const double             Usup,
                                   const double             Vmin,
                                   const double             Vsup,
                                   const double             TolU,
                                   const double             TolV,
                                   const Extrema_ExtFlag    F = Extrema_ExtFlag_MINMAX,
                                   const Extrema_ExtAlgo    A = Extrema_ExtAlgo_Grad);

  Standard_EXPORT void Initialize(const Adaptor3d_Surface& S,
                                  const int                NbU,
                                  const int                NbV,
                                  const double             TolU,
                                  const double             TolV);

  Standard_EXPORT void Initialize(const Adaptor3d_Surface& S,
                                  const int                NbU,
                                  const int                NbV,
                                  const double             Umin,
                                  const double             Usup,
                                  const double             Vmin,
                                  const double             Vsup,
                                  const double             TolU,
                                  const double             TolV);

  //! the algorithm is done with the point P.
  //! An exception is raised if the fields have not
  //! been initialized.
  Standard_EXPORT void Perform(const gp_Pnt& P);

  Standard_EXPORT void SetFlag(const Extrema_ExtFlag F);

  Standard_EXPORT void SetAlgo(const Extrema_ExtAlgo A);

  //! Returns True if the distances are found.
  Standard_EXPORT bool IsDone() const;

  //! Returns the number of extremum distances.
  Standard_EXPORT int NbExt() const;

  //! Returns the value of the Nth resulting square distance.
  Standard_EXPORT double SquareDistance(const int N) const;

  //! Returns the point of the Nth resulting distance.
  Standard_EXPORT const Extrema_POnSurf& Point(const int N) const;

private:
  Standard_EXPORT void BuildTree();

  //! Solves for an extremum from the parameters of a point of the grid.
  Standard_EXPORT void FindSolution(const gp_XY& theParams);

  //! Selection of points to build grid, depending on the type of surface
  Standard_EXPORT void GetGridPoints(const Adaptor3d_Surface& theSurf);

  //! Creation of grid of parametric points
  Standard_EXPORT void BuildGrid(const gp_Pnt& thePoint);

  //! Computes the nodes of the grid and all that does not depend on the projected point.
  void buildNodes();

  //! Returns the element nearest to the point of an edge between two neighbour nodes: a node, or
  //! the edge itself, whose inner point is then computed.
  int nearestOfEdge(const int     theNode0,
                    const int     theNode1,
                    const double  theSqrLength,
                    const double  theDiffTol,
                    const gp_Pnt& thePoint);

  //! Stores the inner point of an edge or of a face.
  void setInnerPoint(const int theElement, const gp_XY& theParams, const gp_Pnt& thePoint);

  //! Returns true if the element nearest to the point on the face of the grid is a minimum to be
  //! solved from this face.
  bool isMinimumOfFace(const int theU, const int theV) const;

private:
  // disallow copies
  Extrema_GenExtPS(const Extrema_GenExtPS&)            = delete;
  Extrema_GenExtPS& operator=(const Extrema_GenExtPS&) = delete;

private:
  bool   myDone;
  bool   myInit;
  double myumin;
  double myusup;
  double myvmin;
  double myvsup;
  int    myusample;
  int    myvsample;
  double mytolu;
  double mytolv;

  NCollection_Handle<NCollection_UBTree<int, Bnd_Sphere>> mySphereUBTree;
  occ::handle<NCollection_HArray1<Bnd_Sphere>>            mySphereArray;
  Extrema_FuncPSNorm                                      myF;
  const Adaptor3d_Surface*                                myS;
  Extrema_ExtFlag                                         myFlag;
  Extrema_ExtAlgo                                         myAlgo;
  occ::handle<NCollection_HArray1<double>>                myUParams;
  occ::handle<NCollection_HArray1<double>>                myVParams;

  // The grid is recounted for every projected point, so what is read for each cell is kept apart
  // and small. An element of the grid is told by one number: the slot of the node (i, j), that is
  // i * myStride + j, for a node; plus myNbSlots for the edge from (i, j) to (i + 1, j); plus
  // 2 * myNbSlots for the edge from (i, j) to (i, j + 1); plus 3 * myNbSlots for the face from
  // (i, j) to (i + 1, j + 1). The inner points of edges and faces are written only where the
  // nearest point is not a node.
  static constexpr int THE_NO_ELEMENT = -1;
  int                  myStride       = 0;
  int                  myNbSlots      = 0;
  std::vector<double>  mySqrDistances;    //!< from the projected point, by element
  std::vector<gp_Pnt>  myElementPoints;   //!< by element
  std::vector<gp_XY>   myElementParams;   //!< by element
  std::vector<double>  myUEdgeSqrLengths; //!< by slot
  std::vector<double>  myVEdgeSqrLengths; //!< by slot
  std::vector<int>     myUEdgeNearest;    //!< element nearest to the point, by slot
  std::vector<int>     myVEdgeNearest;    //!< element nearest to the point, by slot
  std::vector<int>     myFaceNearest;     //!< element nearest to the point, by slot
};

#endif // _Extrema_GenExtPS_HeaderFile
