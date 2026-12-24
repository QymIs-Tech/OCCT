// Created on: 1994-06-17
// Created by: Modeling
// Copyright (c) 1994-1999 Matra Datavision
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

#ifndef _BRepFilletAPI_MakeFillet_HeaderFile
#define _BRepFilletAPI_MakeFillet_HeaderFile

#include <BOPAlgo_Operation.hxx>
#include <ChFi3d_Overflow.hxx>
#include <BlendFunc_SectionFamily.hxx>
#include <Standard.hxx>
#include <Standard_DefineAlloc.hxx>
#include <Standard_Handle.hxx>

#include <ChFi3d_FilBuilder.hxx>
#include <BRepFilletAPI_RoundedBox.hxx>
#include <gp_XY.hxx>
#include <NCollection_DataMap.hxx>
#include <TopoDS_Shape.hxx>
#include <TopTools_ShapeMapHasher.hxx>
#include <NCollection_Map.hxx>
#include <BRepFilletAPI_G2Corner.hxx>
#include <BRepFilletAPI_LocalOperation.hxx>
#include <BRepTools_History.hxx>
#include <ChFi3d_FilletShape.hxx>
#include <Standard_Real.hxx>
#include <GeomAbs_Shape.hxx>
#include <gp_Pnt2d.hxx>
#include <optional>
#include <vector>
#include <NCollection_Array1.hxx>
#include <Standard_Integer.hxx>
#include <NCollection_List.hxx>
#include <ChFiDS_CircSection.hxx>
#include <NCollection_HArray1.hxx>
#include <ChFiDS_ErrorStatus.hxx>
class TopoDS_Shape;
class TopoDS_Edge;
class Law_Function;
class TopoDS_Vertex;
class TopOpeBRepBuild_HBuilder;
class Geom_Surface;

//! Describes functions to build fillets on the broken edges of a shell or solid.
//! A MakeFillet object provides a framework for:
//! -   initializing the construction algorithm with a given shape,
//! -   acquiring the data characterizing the fillets,
//! -   building the fillets and constructing the resulting shape, and
//! -   consulting the result.
class BRepFilletAPI_MakeFillet : public BRepFilletAPI_LocalOperation
{
public:
  DEFINE_STANDARD_ALLOC

  //! Initializes the computation of the fillets.
  //! <FShape> sets the type of fillet surface. The
  //! default value is ChFi3d_Rational (classical nurbs
  //! representation of circles). ChFi3d_QuasiAngular
  //! corresponds to a nurbs representation of circles
  //! which parameterisation matches the circle one.
  //! ChFi3d_Polynomial corresponds to a polynomial
  //! representation of circles.
  Standard_EXPORT BRepFilletAPI_MakeFillet(const TopoDS_Shape&      S,
                                           const ChFi3d_FilletShape FShape = ChFi3d_Rational);

  Standard_EXPORT void SetParams(const double Tang,
                                 const double Tesp,
                                 const double T2d,
                                 const double TApp3d,
                                 const double TolApp2d,
                                 const double Fleche);

  //! Changes the parameters of continiuity
  //! InternalContinuity to produce fillet'surfaces with
  //! an continuity Ci (i=0,1 or 2).
  //! By defaultInternalContinuity = GeomAbs_C1.
  //! AngularTolerance is the G1 tolerance between fillet
  //! and support'faces.
  Standard_EXPORT void SetContinuity(const GeomAbs_Shape InternalContinuity,
                                     const double        AngularTolerance);

  //! Adds a fillet contour in the builder (builds a
  //! contour of tangent edges).
  //! The Radius must be set after.
  Standard_EXPORT void Add(const TopoDS_Edge& E) override;

  //! Adds a fillet description in the builder
  //! - builds a contour of tangent edges,
  //! - sets the radius.
  Standard_EXPORT void Add(const double Radius, const TopoDS_Edge& E);

  //! Adds a fillet description in the builder
  //! - builds a contour of tangent edges,
  //! - sets a linear radius evolution law between
  //! the first and last vertex of the spine.
  Standard_EXPORT void Add(const double R1, const double R2, const TopoDS_Edge& E);

  //! Adds a fillet of two legs on the contour of tangent edges begun on E: its line of contact on
  //! the face F stands First from the edge, on the other face Second, and its section is the arc
  //! stretched to them (on faces at 90 deg a quarter of an ellipse; a conic of `SetSection` on the
  //! same three poles). A fillet of two legs is walked between two faces only: one rolled on an
  //! edge at an end is not built.
  Standard_EXPORT void AddLegs(const double       First,
                               const double       Second,
                               const TopoDS_Edge& E,
                               const TopoDS_Face& F);

  //! Adds a fillet description in the builder
  //! - builds a contour of tangent edges,
  //! - sest the radius evolution law.
  Standard_EXPORT void Add(const occ::handle<Law_Function>& L, const TopoDS_Edge& E);

  //! Adds a fillet description in the builder
  //! - builds a contour of tangent edges,
  //! - sets the radius evolution law interpolating the values
  //! given in the array UandR :
  //!
  //! p2d.X() = relative parameter on the spine [0,1]
  //! p2d.Y() = value of the radius.
  Standard_EXPORT void Add(const NCollection_Array1<gp_Pnt2d>& UandR, const TopoDS_Edge& E);

  //! Sets the parameters of the fillet
  //! along the contour of index IC generated using the Add function
  //! in the internal data structure of
  //! this algorithm, where Radius is the radius of the fillet.
  Standard_EXPORT void SetRadius(const double Radius, const int IC, const int IinC);

  //! Sets the parameters of the fillet
  //! along the contour of index IC generated using the Add function
  //! in the internal data structure of this algorithm, where the radius of the
  //! fillet evolves according to a linear evolution law defined
  //! from R1 to R2, between the first and last vertices of the contour of index IC.
  Standard_EXPORT void SetRadius(const double R1, const double R2, const int IC, const int IinC);

  //! Sets the parameters of the fillet
  //! along the contour of index IC generated using the Add function
  //! in the internal data structure of this algorithm, where the radius of the
  //! fillet evolves according to the evolution law L, between the
  //! first and last vertices of the contour of index IC.
  Standard_EXPORT void SetRadius(const occ::handle<Law_Function>& L, const int IC, const int IinC);

  //! Sets the parameters of the fillet
  //! along the contour of index IC generated using the Add function
  //! in the internal data structure of this algorithm,
  //! where the radius of the fillet evolves according to the evolution law
  //! which interpolates the set of parameter and radius pairs given
  //! in the array UandR as follows:
  //! -   the X coordinate of a point in UandR defines a
  //! relative parameter on the contour (i.e. a parameter between 0 and 1),
  //! -   the Y coordinate of a point in UandR gives the
  //! corresponding value of the radius, and the radius evolves
  //! between the first and last vertices of the contour of index IC.
  Standard_EXPORT void SetRadius(const NCollection_Array1<gp_Pnt2d>& UandR,
                                 const int                           IC,
                                 const int                           IinC);

  //! Erases the radius information on the contour of index
  //! IC in the internal data structure of this algorithm.
  //! Use the SetRadius function to reset this data.
  //! Warning
  //! Nothing is done if IC is outside the bounds of the table of contours.
  Standard_EXPORT void ResetContour(const int IC) override;

  //! Returns true if the radius of the fillet along the contour of index IC
  //! in the internal data structure of this algorithm is constant,
  //! Warning
  //! False is returned if IC is outside the bounds of the table
  //! of contours or if E does not belong to the contour of index IC.
  Standard_EXPORT bool IsConstant(const int IC);

  //! Returns the radius of the fillet along the contour of index IC in the
  //! internal data structure of this algorithm
  //! Warning
  //! -   Use this function only if the radius is constant.
  //! -   -1. is returned if IC is outside the bounds of the
  //! table of contours or if E does not belong to the contour of index IC.
  Standard_EXPORT double Radius(const int IC);

  //! Returns true if the radius of the fillet along the edge E of the
  //! contour of index IC in the internal data structure of
  //! this algorithm is constant.
  //! Warning
  //! False is returned if IC is outside the bounds of the table
  //! of contours or if E does not belong to the contour of index IC.
  Standard_EXPORT bool IsConstant(const int IC, const TopoDS_Edge& E);

  //! Returns the radius of the fillet along the edge E of the contour of index
  //! IC in the internal data structure of this algorithm.
  //! Warning
  //! -   Use this function only if the radius is constant.
  //! -   -1 is returned if IC is outside the bounds of the
  //! table of contours or if E does not belong to the contour of index IC.
  Standard_EXPORT double Radius(const int IC, const TopoDS_Edge& E);

  //! Assigns Radius as the radius of the fillet on the edge E
  Standard_EXPORT void SetRadius(const double Radius, const int IC, const TopoDS_Edge& E);

  Standard_EXPORT void SetRadius(const double Radius, const int IC, const TopoDS_Vertex& V);

  Standard_EXPORT bool GetBounds(const int IC, const TopoDS_Edge& E, double& F, double& L);

  Standard_EXPORT occ::handle<Law_Function> GetLaw(const int IC, const TopoDS_Edge& E);

  Standard_EXPORT void SetLaw(const int                        IC,
                              const TopoDS_Edge&               E,
                              const occ::handle<Law_Function>& L);

  //! Assigns FShape as the type of fillet shape built by this algorithm.
  Standard_EXPORT void SetFilletShape(const ChFi3d_FilletShape FShape);

  //! Returns the type of fillet shape built by this algorithm.
  Standard_EXPORT ChFi3d_FilletShape GetFilletShape() const;

  //! Returns the number of contours generated using the
  //! Add function in the internal data structure of this algorithm.
  Standard_EXPORT int NbContours() const override;

  //! Returns the index of the contour in the internal data
  //! structure of this algorithm which contains the edge E of the shape.
  //! This function returns 0 if the edge E does not belong to any contour.
  //! Warning
  //! This index can change if a contour is removed from the
  //! internal data structure of this algorithm using the function Remove.
  Standard_EXPORT int Contour(const TopoDS_Edge& E) const override;

  //! Returns the number of edges in the contour of index I in
  //! the internal data structure of this algorithm.
  //! Warning
  //! Returns 0 if I is outside the bounds of the table of contours.
  Standard_EXPORT int NbEdges(const int I) const override;

  //! Returns the edge of index J in the contour of index I in
  //! the internal data structure of this algorithm.
  //! Warning
  //! Returns a null shape if:
  //! -   I is outside the bounds of the table of contours, or
  //! -   J is outside the bounds of the table of edges of the index I contour.
  Standard_EXPORT const TopoDS_Edge& Edge(const int I, const int J) const override;

  //! Removes the contour in the internal data structure of
  //! this algorithm which contains the edge E of the shape.
  //! Warning
  //! Nothing is done if the edge E does not belong to the
  //! contour in the internal data structure of this algorithm.
  Standard_EXPORT void Remove(const TopoDS_Edge& E) override;

  //! Returns the length of the contour of index IC in the
  //! internal data structure of this algorithm.
  //! Warning
  //! Returns -1. if IC is outside the bounds of the table of contours.
  Standard_EXPORT double Length(const int IC) const override;

  //! Returns the first vertex of the contour of index IC
  //! in the internal data structure of this algorithm.
  //! Warning
  //! Returns a null shape if IC is outside the bounds of the table of contours.
  Standard_EXPORT TopoDS_Vertex FirstVertex(const int IC) const override;

  //! Returns the last vertex of the contour of index IC
  //! in the internal data structure of this algorithm.
  //! Warning
  //! Returns a null shape if IC is outside the bounds of the table of contours.
  Standard_EXPORT TopoDS_Vertex LastVertex(const int IC) const override;

  //! Returns the curvilinear abscissa of the vertex V on the
  //! contour of index IC in the internal data structure of this algorithm.
  //! Warning
  //! Returns -1. if:
  //! -   IC is outside the bounds of the table of contours, or
  //! -   V is not on the contour of index IC.
  Standard_EXPORT double Abscissa(const int IC, const TopoDS_Vertex& V) const override;

  //! Returns the relative curvilinear abscissa (i.e. between 0
  //! and 1) of the vertex V on the contour of index IC in the
  //! internal data structure of this algorithm.
  //! Warning
  //! Returns -1. if:
  //! -   IC is outside the bounds of the table of contours, or
  //! -   V is not on the contour of index IC.
  Standard_EXPORT double RelativeAbscissa(const int IC, const TopoDS_Vertex& V) const override;

  //! Returns true if the contour of index IC in the internal
  //! data structure of this algorithm is closed and tangential
  //! at the point of closure.
  //! Warning
  //! Returns false if IC is outside the bounds of the table of contours.
  Standard_EXPORT bool ClosedAndTangent(const int IC) const override;

  //! Returns true if the contour of index IC in the internal
  //! data structure of this algorithm is closed.
  //! Warning
  //! Returns false if IC is outside the bounds of the table of contours.
  Standard_EXPORT bool Closed(const int IC) const override;

  //! Builds the fillets on all the contours in the internal data
  //! structure of this algorithm and constructs the resulting shape.
  //! Use the function IsDone to verify that the filleted shape
  //! is built. Use the function Shape to retrieve the filleted shape.
  //! Warning
  //! The construction of fillets implements highly complex
  //! construction algorithms. Consequently, there may be
  //! instances where the algorithm fails, for example if the
  //! data defining the radius of the fillet is not compatible
  //! with the geometry of the initial shape. There is no initial
  //! analysis of errors and they only become evident at the
  //! construction stage.
  //! Additionally, in the current software release, the
  //! following cases are not handled:
  //! -   the end point of the contour is the point of
  //! intersection of 4 or more edges of the shape, or
  //! -   the intersection of the fillet with a face which limits
  //! the contour is not fully contained in this face.
  Standard_EXPORT void Build(
    const Message_ProgressRange& theRange = Message_ProgressRange()) override;

  //! Reinitializes this algorithm, thus canceling the effects of the Build function.
  //! This function allows modifications to be made to the
  //! contours and fillet parameters in order to rebuild the shape.
  Standard_EXPORT void Reset() override;

  //! Returns the internal topology building algorithm.
  Standard_EXPORT occ::handle<TopOpeBRepBuild_HBuilder> Builder() const;

  //! Returns the list of shapes generated from the
  //! shape <EorV>.
  Standard_EXPORT const NCollection_List<TopoDS_Shape>& Generated(
    const TopoDS_Shape& EorV) override;

  //! Returns the list of shapes modified from the shape
  //! <F>.
  Standard_EXPORT const NCollection_List<TopoDS_Shape>& Modified(const TopoDS_Shape& F) override;

  Standard_EXPORT bool IsDeleted(const TopoDS_Shape& F) override;

  //! returns the number of surfaces
  //! after the shape creation.
  Standard_EXPORT int NbSurfaces() const;

  //! Return the faces created for surface <I>.
  Standard_EXPORT const NCollection_List<TopoDS_Shape>& NewFaces(const int I);

  Standard_EXPORT void Simulate(const int IC) override;

  Standard_EXPORT int NbSurf(const int IC) const override;

  Standard_EXPORT occ::handle<NCollection_HArray1<ChFiDS_CircSection>> Sect(
    const int IC,
    const int IS) const override;

  //! Returns the number of contours where the computation
  //! of the fillet failed
  Standard_EXPORT int NbFaultyContours() const;

  //! for each I in [1.. NbFaultyContours] returns the index IC of
  //! the contour where the computation of the fillet failed.
  //! the method NbEdges(IC) gives the number of edges in the contour IC
  //! the method Edge(IC,ie) gives the edge number ie of the contour IC
  Standard_EXPORT int FaultyContour(const int I) const;

  //! returns the number of surfaces which have been
  //! computed on the contour IC
  Standard_EXPORT int NbComputedSurfaces(const int IC) const;

  //! returns the surface number IS concerning the contour IC
  Standard_EXPORT occ::handle<Geom_Surface> ComputedSurface(const int IC, const int IS) const;

  //! returns the number of vertices where the computation failed
  Standard_EXPORT int NbFaultyVertices() const;

  //! returns the vertex where the computation failed
  Standard_EXPORT TopoDS_Vertex FaultyVertex(const int IV) const;

  //! Sets whether an edge added takes along the edges tangent to it (on by default). Off, only the edges added are
  //! filleted: tangent edges added join one contour, each keeping the radius it was added with, and a contour stops
  //! where its neighbour is tangent and not added. Set before the first edge is added.
  Standard_EXPORT void SetTangentPropagation(const bool theToPropagate);

  //! Sets the distance a corner of three or more fillets stands back from its vertex along each of them: each fillet
  //! stops that far from the vertex and a patch fills the corner. Zero (by default) leaves the corner as the fillets
  //! meet there (a ball where the radii are equal).
  Standard_EXPORT void SetCornerSetback(const double theDistance);

  //! Sets what the fillet does where its contact runs off its face past an edge into a face that is
  //! no tangent continuation of it: rolls along the edge (ChFi3d_KeepEdge, by default), or keeps
  //! touching the surface of its face and is cut where it meets the face beyond
  //! (ChFi3d_KeepSurface). Set before Build.
  Standard_EXPORT void SetOverflow(const ChFi3d_Overflow theOverflow);

  //! Sets what the blend of the contour holding theEdge does where its contact runs off its face,
  //! over the mode set for every contour.
  Standard_EXPORT void SetOverflow(const TopoDS_Edge& theEdge, const ChFi3d_Overflow theOverflow);

  //! Whether contour IC, asked rolled along its edge (ChFi3d_KeepEdge), was built kept on the
  //! surface of its face instead by the last Build: its end closes on no face there otherwise (an
  //! edge R3 between the rounded feet of two bosses, whose end holds only with the ball on the
  //! plate's side extended into the boss).
  Standard_EXPORT bool IsLaidOnSurface(const int IC) const;

  //! Whether the last Build was stopped through its range.
  bool IsStopped() const { return myBuilder.IsStopped() || myStoppedLaying; }

  //! The work the rounding did since it was made: the pairs of stripes looked at, the curves
  //! hatched, the faces read.
  ChFi3d_WorkDone WorkDone() const { return myBuilder.WorkDone(); }

  //! Sets the curve of the sections of the fillet along the contour of index IC: the arc of its
  //! radius by default; a conic of shoulder Rho (`BlendFunc_ConicSection`) or a curve of curvature
  //! zero at both its contact points (`BlendFunc_CurvatureContinuousSection`) between the same
  //! contact points, tangent to the faces there. Laid on every stripe, onto an edge too.
  Standard_EXPORT void SetSection(const BlendFunc_SectionFamily& theFamily, const int IC);

  //! Sets how the radius of the contour IC runs between the radii given at points along it: a
  //! smooth curve through them (the default), or a straight line between each two.
  Standard_EXPORT void SetRadiusTransition(const ChFiDS_RadiusTransition theTransition,
                                           const int                     IC);

  //! returns the words of the failure at the IV'th faulty vertex (the message of the exception that stopped the
  //! corner there); empty when the computation said nothing
  Standard_EXPORT TCollection_AsciiString FaultyVertexMessage(const int IV) const;

  //! returns the words of the failure of the contour IC (the message of the exception that stopped it); empty when
  //! it did not fail or said nothing
  Standard_EXPORT TCollection_AsciiString StripeMessage(const int IC) const;

  //! returns true if a part of the result has been computed
  //! if the filling in a corner failed a shape with a hole is returned
  Standard_EXPORT bool HasResult() const;

  //! if (HasResult()) returns the partial result
  Standard_EXPORT TopoDS_Shape BadShape() const;

  //! returns the status concerning the contour IC in case of error
  //! ChFiDS_Ok : the computation is Ok
  //! ChFiDS_StartsolFailure : the computation can't start, perhaps the
  //! the radius is too big
  //! ChFiDS_TwistedSurface : the computation failed because of a twisted
  //! surface
  //! ChFiDS_WalkingFailure : there is a problem in the walking
  //! ChFiDS_StripesCross : the stripe crosses the stripe of a neighbouring contour
  //! ChFiDS_FaceEaten : the blends meeting across a face they eat whole left no sound body
  //! ChFiDS_Error: other error different from above
  Standard_EXPORT ChFiDS_ErrorStatus StripeStatus(const int IC) const;

private:
  //! The radii every edge added was asked with set again on the contour IC: a contour that took in edges added
  //! before (the propagation along tangent edges off) is built anew from the last edge added.
  void SetAskedRadii(const int IC);

  //! The radius every edge of the body is asked at, one constant radius on every contour; 0 where
  //! the edges asked are not every edge of the body or not at one radius.
  double OneRadiusOnEveryEdge();

  //! The fillet of three contours laid by parts where the walk refuses them as stripes crossing
  //! (ChFiDS_StripesCross): the two apart, of one edge each and not parallel, meeting past the
  //! short one touching both, every contour at one radius, every edge a line between planes meeting
  //! convex, no vertex with three asked edges - the common of the fillet without each of the two,
  //! the parts built with the propagation and the overflow of every contour; false, nothing laid,
  //! where the contours are not such a corner.
  bool ComposeAcrossTheCrossing();

  //! THE CONTOURS MEETING IN RIDGES (ChFi3d_Builder::RidgePairs) AND REFUSED, composed: the
  //! fillets of the contours sharing no ridge, each built on the body on its own, united where
  //! every edge asked is concave (each only adds material) and their common taken where every one
  //! is convex (each only takes it away). Contours meeting at a vertex stay in one part, the corner
  //! being of them all. False, nothing laid, where edges of both kinds are asked or one is of both,
  //! a contour is of a radius that varies, two contours of one ridge meet at a vertex, a part is
  //! refused, the result is not sound, or a rounding is left with none of the faces of its edges.
  bool ComposeAcrossTheRidges(const Message_ProgressRange& theRange);

  //! The fillets theParts of this body joined by theHow, laid as the result (myLaid) with the
  //! history of each part carried through; the pieces the join cut a face into are merged, two
  //! faces of the body stay two. False, nothing laid, where the join fails or is stopped, is not
  //! sound or has not as many solids as the body.
  bool LayJoined(const std::vector<BRepFilletAPI_MakeFillet*>& theParts,
                 const BOPAlgo_Operation                       theHow,
                 const Message_ProgressRange&                  theRange);

  //! THE CORNERS OF CURVATURE CONTINUOUS ROUNDINGS LAID CURVATURE CONTINUOUS
  //! (BRepFilletAPI_G2Corner): each face the walk filled a corner with, every stripe beside it of a
  //! section continuous in curvature, is laid again on its own as pieces G2 across its borders, the
  //! result and its history laid otherwise; a corner whose pieces do not lay stays as the walk laid
  //! it.
  void LayG2Corners();

  //! THE PIECES OF ONE STRIPE ON ONE SURFACE JOINED (BRepFilletAPI_TwinPieces) where the cut
  //! between them leaves one the check refuses, the result and its history laid otherwise.
  void JoinTwinPieces();

  //! THE CONTOURS ROLLED ALONG THEIR EDGES WHOSE ENDS CLOSE ON NO FACE (the contours refused, or
  //! every one where only a vertex is), every contour of a constant radius, built afresh through
  //! theRange kept on their surfaces, after every other way of laying the refusal: the result and
  //! its history laid from that build and the contours recorded (IsLaidOnSurface); false where
  //! that is refused too or a contour is of a radius that varies.
  bool LayOnSurfaceWhereTheEdgeCannot(const Message_ProgressRange& theRange);

  //! THE CONTOURS REFUSED WHERE A SIDE WALKED ON ITS FACE EXTENDED PAST A WALL IT RAN OFF ONTO
  //! (ChFi3d_Builder::RanOffAWall), every contour built afresh through theRange with such a side
  //! ended as the walk ends it: the result and its history laid from that build; false where no
  //! contour refused ran off a wall, a contour is of a radius that varies, or that build is refused
  //! too.
  bool WalkAsItEndsWhereRunningOffFails(const Message_ProgressRange& theRange);

  //! What the walk of the blends came to: a shape, sound or not, or a refusal.
  enum class WalkCame
  {
    Done,
    Refused
  };

  //! THE EDGE AT AN END OF A CONTOUR CUT IN TWO BY A VERTEX OF NO OTHER EDGE, both parts on one
  //! line or circle between the same faces, made one where the walk refuses the contour or lays a
  //! shape not sound: the walk lays a piece an edge of the spine, and a contact that leaves the
  //! face before the cut leaves a piece crossing its own end, or none. A rounding of the edge next
  //! to it leaves such a cut, its corner standing as a vertex: past it at R2, the next edge is
  //! refused from R2 on, or laid a face crossing itself. A sound shape of the walk is left. Every
  //! contour is built through theRange on the body with those edges joined, the result and its
  //! history laid from that build; false where no contour ends so, one is of a radius that varies,
  //! that build is refused, or its result is not sound.
  bool LayWithCutEdgesJoined(const WalkCame theWalk, const Message_ProgressRange& theRange);

  //! The contours of this fillet given to thePart (CopyInto) are built through theRange, its edges
  //! left as they are, and laid as the result of this one with the history (TakeLaid); false where
  //! they are refused or stopped.
  bool LayFrom(BRepFilletAPI_MakeFillet&             thePart,
               const Message_ProgressRange&          theRange,
               const occ::handle<BRepTools_History>& theOntoPart);

  //! The result laid (myLaid) taken as the result of this fillet: done, its faces mapped.
  void TakeTheLaid();

  //! The result of thePart, built afresh on the body of this fillet, laid as the result of this
  //! one with its history: each face, edge and vertex of the body bound to what thePart made of it,
  //! or of its image in the body of thePart (theOntoPart, null for the same body).
  void TakeLaid(
    BRepFilletAPI_MakeFillet&             thePart,
    const occ::handle<BRepTools_History>& theOntoPart = occ::handle<BRepTools_History>());

  //! thePart given the settings and the contours of this fillet, but the contours theLeft,
  //! the contours of theOnSurface kept on their surfaces; the edges are given by their images in
  //! the body of thePart (theOntoPart, null for the same body).
  void CopyInto(
    BRepFilletAPI_MakeFillet&             thePart,
    const NCollection_Map<int>&           theLeft,
    const NCollection_Map<int>&           theOnSurface,
    const occ::handle<BRepTools_History>& theOntoPart = occ::handle<BRepTools_History>());

  //! theShape laid as the result, its history the history so far carried through theSplits (a face
  //! of the result replaced stands for the faces it became); theResult the faces of the result
  //! before.
  void LayAgain(const TopoDS_Shape&                                           theShape,
                const BRepFilletAPI_G2Corner::Images&                         theSplits,
                const NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>& theResult);

  ChFi3d_FilBuilder                                              myBuilder;
  //! The new faces of a contour as the result holds them, answered by NewFaces.
  NCollection_List<TopoDS_Shape> myNewFaces;
  //! The body the fillet is built on.
  TopoDS_Shape myBody;

  //! Whether tolerances were given before any edge was added, or after: a spine takes the tolerance
  //! of the walk when its edge is added, and the walk goes at the least of theirs.
  enum class ParamsGiven
  {
    BeforeEdges,
    AfterEdges
  };

  //! The tolerances of the walk as SetParams was given them, and when.
  struct Params
  {
    ParamsGiven When;
    double Tang;
    double Tesp;
    double T2d;
    double TApp3d;
    double TolApp2d;
    double Fleche;
  };

  //! The continuity of the surfaces as SetContinuity was given it.
  struct Continuity
  {
    GeomAbs_Shape Internal;
    double        AngleTol;
  };

  //! The tolerances given, replayed on the parts of a composition; empty where none was given.
  std::optional<Params> myParams;
  //! The continuity given, replayed likewise; empty where none was given.
  std::optional<Continuity> myContinuity;

  //! The build of `Build`, the ways of laying a refused rounding otherwise as `myLaysOtherwise`
  //! says.
  Standard_EXPORT void BuildLaid(const Message_ProgressRange& theRange);

  //! Whether a fillet refused by the walk of the blends is laid otherwise.
  enum class LaysOtherwise
  {
    Yes,
    No
  };

  //! Whether a refused build joins the edges its contours end with (LayWithCutEdgesJoined).
  enum class CutEdges
  {
    Joined,
    LeftAsTheyAre
  };

  CutEdges myCutEdges = CutEdges::Joined;

  //! Whether a refused build is laid otherwise (BRepFilletAPI_RoundedBox,
  //! ComposeAcrossTheCrossing, ComposeAcrossTheRidges): not for the parts a composition builds.
  LaysOtherwise myLaysOtherwise = LaysOtherwise::Yes;
  //! The fillet laid otherwise where the walk of the blends refuses it: every edge of a box at half
  //! its least side, a corner of two mitres composed.
  BRepFilletAPI_LaidShape                                           myLaid;
  //! the contours asked rolled along their edges and built kept on their surfaces
  NCollection_Map<int> myLaidOnSurface;
  //! whether the build kept on the surface was stopped through its range
  bool                                                              myStoppedLaying = false;
  NCollection_Map<TopoDS_Shape, TopTools_ShapeMapHasher>         myMap;
  NCollection_DataMap<TopoDS_Shape, gp_XY, TopTools_ShapeMapHasher> myAskedRadii;
};

#endif // _BRepFilletAPI_MakeFillet_HeaderFile
