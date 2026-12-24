// Created on: 1992-02-11
// Created by: Christian CAILLET
// Copyright (c) 1992-1999 Matra Datavision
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

#ifndef _StepData_StepReaderTool_HeaderFile
#define _StepData_StepReaderTool_HeaderFile

#include <Standard.hxx>
#include <Standard_DefineAlloc.hxx>
#include <Standard_Handle.hxx>

#include <Interface_GeneralLib.hxx>
#include <Interface_ReaderLib.hxx>
#include <Interface_FileReaderTool.hxx>
#include <Standard_Integer.hxx>
class StepData_FileRecognizer;
class StepData_StepReaderData;
class StepData_Protocol;
class Interface_Check;
class Standard_Transient;
class Interface_InterfaceModel;

//! Specific FileReaderTool for Step; works with FileReaderData
//! provides references evaluation, plus access to literal data
//! and specific methods defined by FileReaderTool
//! Remarks : works with a ReaderLib to load Entities
class StepData_StepReaderTool : public Interface_FileReaderTool
{
public:
  DEFINE_STANDARD_ALLOC

  //! creates StepReaderTool to work with a StepReaderData according
  //! to a Step Protocol. Defines the ReaderLib at this time
  Standard_EXPORT StepData_StepReaderTool(const occ::handle<StepData_StepReaderData>& reader,
                                          const occ::handle<StepData_Protocol>&       protocol);

  //! Bounds empty entities to records, uses default Recognition
  //! provided by ReaderLib and ReaderModule. Also calls computation
  //! of references (SetEntityNumbers from StepReaderData)
  //! Works only on data entities (skips header)
  //! <optimize> given False allows to test some internal algorithms
  //! which are normally avoided (see also StepReaderData)
  //! Returns False when a break of theProgress stopped it
  Standard_EXPORT bool Prepare(const bool                   optimize    = true,
                               const Message_ProgressRange& theProgress = Message_ProgressRange());

  //! Bounds empty entities to records, works with a specific
  //! FileRecognizer, stored and later used in Recognize
  //! Works only on data entities (skips header)
  //! <optimize : same as above, and so is the result
  Standard_EXPORT bool Prepare(const occ::handle<StepData_FileRecognizer>& reco,
                               const bool                                  optimize = true,
                               const Message_ProgressRange& theProgress = Message_ProgressRange());

  //! recognizes records, by asking either ReaderLib (default) or
  //! FileRecognizer (if defined) to do so. <ach> is to call
  //! RecognizeByLib
  Standard_EXPORT bool Recognize(const int                        num,
                                 occ::handle<Interface_Check>&    ach,
                                 occ::handle<Standard_Transient>& ent) override;

  //! bounds empty entities and sub-lists to header records
  //! works like Prepare + SetEntityNumbers, but for header
  //! (N.B.: in Header, no Ident and no reference)
  //! FileRecognizer is to specify Entities which are allowed to be
  //! defined in the Header (not every type can be)
  Standard_EXPORT void PrepareHeader(const occ::handle<StepData_FileRecognizer>& reco);

  //! fills model's header; that is, gives to it Header entities
  //! and commands their loading. Also fills StepModel's Global
  //! Check from StepReaderData's GlobalCheck
  Standard_EXPORT void BeginRead(const occ::handle<Interface_InterfaceModel>& amodel) override;

  //! fills an entity, given record no; works by using a ReaderLib
  //! to load each entity, which must be a Transient
  //! Actually, returned value is True if no fail, False else
  Standard_EXPORT bool AnalyseRecord(const int                              num,
                                     const occ::handle<Standard_Transient>& anent,
                                     occ::handle<Interface_Check>&          acheck) override;

  //! Ends file reading after reading all the entities
  //! Here, it binds in the model, Idents to Entities (for checks)
  Standard_EXPORT void EndRead(const occ::handle<Interface_InterfaceModel>& amodel) override;

protected:
  //! Recognizes records: those of one type are created by the case found for the first of them, but
  //! those of complex types, which are recognized by all their components.
  Standard_EXPORT void RecognizePortion(
    const std::vector<int>&                             theRecords,
    const int                                           theFirst,
    const int                                           theLast,
    const std::function<void(const int, Recognition&)>& theTake) override;

  //! Records are recognised in parallel by the library; a recognizer given keeps what it found
  //! last, so it is asked by one thread.
  Standard_EXPORT bool IsRecognitionParallel() const override;

  //! Records of a STEP file are analysed in parallel: the data of the file are only read, and every
  //! module fills the entity of its record alone.
  Standard_EXPORT bool IsAnalysisParallel() const override;

  //! False for a usage of a component in an assembly, which looks into the entity it refers to, and
  //! for a record with a text of control directives, whose faults go to the one check of the file.
  Standard_EXPORT bool IsRecordIndependent(
    const int                              theNum,
    const occ::handle<Standard_Transient>& theEntity) const override;

private:
  //! The data of the tool as what they are. Each record is asked about by several threads at once,
  //! so no handle to what they all share is copied for one.
  occ::handle<StepData_StepReaderData> myRecords;
  occ::handle<StepData_FileRecognizer> thereco;
  Interface_GeneralLib                 theglib;
  Interface_ReaderLib                  therlib;
};

#endif // _StepData_StepReaderTool_HeaderFile
