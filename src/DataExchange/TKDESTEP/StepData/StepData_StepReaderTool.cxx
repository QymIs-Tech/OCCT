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

#include <Interface_Check.hxx>
#include <Interface_GeneralModule.hxx>
#include <MoniTool_Macros.hxx>
#include <Message.hxx>
#include <Message_Messenger.hxx>
#include <Standard_ErrorHandler.hxx>
#include <Standard_Failure.hxx>
#include <Standard_Transient.hxx>
#include <StepData_FileRecognizer.hxx>
#include <StepData_Protocol.hxx>
#include <StepData_ReadWriteModule.hxx>
#include <StepData_StepModel.hxx>
#include <StepData_StepReaderData.hxx>
#include <StepData_StepReaderTool.hxx>
#include <StepData_UndefinedEntity.hxx>
#include <StepRepr_AssemblyComponentUsage.hxx>
#include <TCollection_AsciiString.hxx>

#include <cstring>

//=================================================================================================

// Constructor: Initialize the STEP reader tool with reader data and protocol
StepData_StepReaderTool::StepData_StepReaderTool(const occ::handle<StepData_StepReaderData>& reader,
                                                 const occ::handle<StepData_Protocol>& protocol)
    : myRecords(reader),
      theglib(protocol), // General library from protocol
      therlib(protocol)  // Reader library from protocol
{
  SetData(reader, protocol);
}

//=================================================================================================

// Recognize and create an entity from a STEP record number
// Returns true if recognition was successful
bool StepData_StepReaderTool::Recognize(const int                        num,
                                        occ::handle<Interface_Check>&    ach,
                                        occ::handle<Standard_Transient>& ent)
{
  //  occ::handle<Standard_Transient> bid;  // not used
  //  return thereco->Evaluate(thetypes.Value(num),bid);

  // Recognizer: It ensures the Recognition (-> Restrictive list of types)
  // If a specific recognizer is available, use it for type recognition
  if (!thereco.IsNull())
  {
    DeclareAndCast(StepData_StepReaderData, stepdat, Data());
    return thereco->Evaluate(stepdat->RecordType(num), ent);
  }

  // No Recognizer: Recognition by the library
  // Fall back to standard library recognition when no specific recognizer is set
  return RecognizeByLib(num, theglib, therlib, ach, ent);
}

//=================================================================================================

void StepData_StepReaderTool::RecognizePortion(
  const std::vector<int>&                             theRecords,
  const int                                           theFirst,
  const int                                           theLast,
  const std::function<void(const int, Recognition&)>& theTake)
{
  Interface_GeneralLib aGeneral = theglib;
  Interface_ReaderLib  aReader  = therlib;
  std::vector<LibCase> aCases(static_cast<size_t>(myRecords->NbRecordTypes()) + 1);
  Recognition          aWhat;
  aWhat.Check = new Interface_Check;
  for (int anIndex = theFirst; anIndex < theLast; ++anIndex)
  {
    const int aNum = theRecords[anIndex];
    aWhat.Entity.Nullify();
    LibCase& aCase = aCases[myRecords->RecordTypeNumber(aNum)];
    if (!thereco.IsNull())
    {
      aWhat.IsDone = Recognize(aNum, aWhat.Check, aWhat.Entity);
    }
    else if (myRecords->IsComplex(aNum))
    {
      aWhat.IsDone = RecognizeByLib(aNum, aGeneral, aReader, aWhat.Check, aWhat.Entity);
    }
    else if (!aCase.Module.IsNull())
    {
      aWhat.IsDone = aCase.Module->NewVoid(aCase.Number, aWhat.Entity);
    }
    else
    {
      aWhat.IsDone = FindLibCase(aNum, aGeneral, aReader, aWhat.Check, aWhat.Entity, aCase);
    }
    theTake(aNum, aWhat);
  }
}

// ....         Preparation methods specific to StepReaderTool         ....

//=================================================================================================

// Prepare the reader tool with a file recognizer and optimization flag
bool StepData_StepReaderTool::Prepare(const occ::handle<StepData_FileRecognizer>& reco,
                                      const bool                                  optim,
                                      const Message_ProgressRange&                theProgress)
{
  thereco = reco;                     // Store the recognizer for later use
  return Prepare(optim, theProgress); // Continue with standard preparation
}

//=================================================================================================

bool StepData_StepReaderTool::Prepare(const bool optim, const Message_ProgressRange& theProgress)
{
  // SetEntityNumbers has been moved to ReaderData side, because of many accesses
  // Check if error handling is enabled to decide on exception handling strategy
  bool erh = ErrorHandle();
  DeclareAndCast(StepData_StepReaderData, stepdat, Data());
  if (erh)
  {
    try
    {
      OCC_CATCH_SIGNALS
      return stepdat->SetEntityNumbers(optim, theProgress) && SetEntities(theProgress);
    }
    catch (Standard_Failure const& anException)
    {
      Message_Messenger::StreamBuffer sout = Message::SendInfo();
      sout << " Exception Raised during Preparation :\n";
      sout << anException.what();
      sout << "\n Now, trying to continue, but with presomption of failure\n";
    }
    return true;
  }
  return stepdat->SetEntityNumbers(optim, theProgress) && SetEntities(theProgress);
}

// ....            Header Management: Preparation, reading            .... //

//=================================================================================================

// Prepare header entities by recognizing their types and binding them
void StepData_StepReaderTool::PrepareHeader(const occ::handle<StepData_FileRecognizer>& reco)
{
  int i = 0; // Index for iterating through header records

  // Type recognition
  DeclareAndCast(StepData_StepReaderData, stepdat, Data());
  while ((i = stepdat->FindNextHeaderRecord(i)) != 0)
  {
    occ::handle<Standard_Transient> ent;
    // A Recognizer was provided: it sets a restrictive list of recognized types
    if (!reco.IsNull())
    {
      // Try to recognize the entity type using the provided recognizer
      if (!reco->Evaluate(stepdat->RecordType(i), ent))
      {
        // If recognition fails, create an unknown entity
        ent = Protocol()->UnknownEntity();
      }
    }
    else
    {
      // No Recognizer: Recognition by the library
      occ::handle<Interface_Check> ach = new Interface_Check; // should this be listed...?
      RecognizeByLib(i, theglib, therlib, ach, ent);
    }
    if (ent.IsNull())
    {
      ent = Protocol()->UnknownEntity();
    }
    stepdat->BindEntity(i, ent);
  }

  // Remaining reference resolution: only concerns sub-lists
  // Handled by ReaderData
  stepdat->PrepareHeader();
}

// ....   Methods for reading the Model (after preparation)   .... //

//=================================================================================================

// Begin reading process: clear model header and process header entities
void StepData_StepReaderTool::BeginRead(const occ::handle<Interface_InterfaceModel>& amodel)
{
  Message_Messenger::StreamBuffer sout = Message::SendTrace();
  DeclareAndCast(StepData_StepModel, model, amodel);
  DeclareAndCast(StepData_StepReaderData, stepdat, Data());

  model->ClearHeader();
  model->SetGlobalCheck(stepdat->GlobalCheck());
  int i = 0;
  while ((i = stepdat->FindNextHeaderRecord(i)) != 0)
  {
    occ::handle<Standard_Transient> ent = stepdat->BoundEntity(i);
    occ::handle<Interface_Check>    ach = new Interface_Check(ent);
    AnalyseRecord(i, ent, ach);
    if (ent->IsKind(STANDARD_TYPE(StepData_UndefinedEntity)))
    {
      TCollection_AsciiString mess("Header Entity not Recognized, StepType: ");
      mess.AssignCat(stepdat->RecordType(i));
      ach->AddWarning(mess.ToCString());
    }
    if (ach->HasFailed() || ach->HasWarnings())
    {
      occ::handle<Interface_Check> mch = model->GlobalCheck();
      mch->GetMessages(ach);
      model->SetGlobalCheck(mch);
    }
    model->AddHeaderEntity(ent);
    if (ach->HasWarnings())
    {
      occ::handle<Interface_Check> mch    = model->GlobalCheck();
      int                          nbmess = ach->NbWarnings();
      sout << nbmess << " Warnings on Reading Header Entity N0." << i << ":";
      if (!ent.IsNull())
      {
        sout << ent->DynamicType()->Name() << '\n';
      }
      for (int nf = 1; nf <= nbmess; nf++)
      {
        sout << ach->CWarning(nf) << "\n";
      }
    }
    if (ach->HasFailed())
    {
      occ::handle<Interface_Check> mch    = model->GlobalCheck();
      int                          nbmess = ach->NbFails();
      sout << " Fails on Reading Header Entity N0." << i << ":";
      if (!ent.IsNull())
      {
        sout << ent->DynamicType()->Name() << '\n';
      }
      for (int nf = 1; nf <= nbmess; nf++)
      {
        sout << ach->CFail(nf) << "\n";
      }
    }
  }
}

//=================================================================================================

// Analyze a STEP record and populate the corresponding entity
// Returns true if analysis was successful (no failures)
bool StepData_StepReaderTool::AnalyseRecord(const int                              num,
                                            const occ::handle<Standard_Transient>& anent,
                                            occ::handle<Interface_Check>&          acheck)
{
  const occ::handle<StepData_StepReaderData>& stepdat = myRecords;
  int                                         CN      = 0;
  // Try to find appropriate reader module for this entity type
  const auto* module = dynamic_cast<const StepData_ReadWriteModule*>(therlib.Find(anent, CN).get());
  if (module != nullptr)
  {
    module->ReadStep(CN, stepdat, num, acheck, anent);
  }
  else
  {
    // Not found: try UndefinedEntity from StepData
    DeclareAndCast(StepData_UndefinedEntity, und, anent);
    if (und.IsNull())
    {
      acheck->AddFail("# Entity neither Recognized nor set as UndefinedEntity from StepData #");
    }
    else
    {
      und->ReadRecord(stepdat, num, acheck);
    }
  }
  return (!acheck->HasFailed());
}

//=================================================================================================

bool StepData_StepReaderTool::IsRecognitionParallel() const
{
  return thereco.IsNull();
}

//=================================================================================================

bool StepData_StepReaderTool::IsAnalysisParallel() const
{
  return true;
}

//=================================================================================================

//! Whether a text of record theNum, or of a list inside it, holds a control directive.
static bool hasDirective(const occ::handle<StepData_StepReaderData>& theData, const int theNum)
{
  const int aNbParams = theData->NbParams(theNum);
  for (int aParam = 1; aParam <= aNbParams; ++aParam)
  {
    const Interface_ParamType aType = theData->ParamType(theNum, aParam);
    if (aType == Interface_ParamText)
    {
      if (std::strchr(theData->ParamCValue(theNum, aParam), '\\') != nullptr)
      {
        return true;
      }
    }
    else if (aType == Interface_ParamSub
             && hasDirective(theData, theData->ParamNumber(theNum, aParam)))
    {
      return true;
    }
  }
  return false;
}

//=================================================================================================

bool StepData_StepReaderTool::IsRecordIndependent(
  const int                              theNum,
  const occ::handle<Standard_Transient>& theEntity) const
{
  if (theEntity->IsKind(STANDARD_TYPE(StepRepr_AssemblyComponentUsage)))
  {
    return false;
  }
  // the parts of an entity of several types stand in records that follow one another
  for (int aNum = theNum; aNum > 0; aNum = myRecords->NextForComplex(aNum))
  {
    if (hasDirective(myRecords, aNum))
    {
      return false;
    }
  }
  return true;
}

//=================================================================================================

// Finish reading process: set entity labels from record identifiers
void StepData_StepReaderTool::EndRead(const occ::handle<Interface_InterfaceModel>& amodel)
{
  DeclareAndCast(StepData_StepReaderData, stepdat, Data());
  DeclareAndCast(StepData_StepModel, stepmodel, amodel);
  if (stepmodel.IsNull())
  {
    return;
  }
  // The model takes the entities in the order of the records, so the number of one is mostly the
  // next after the one before.
  int i       = 0;
  int aNumber = 0;
  while ((i = stepdat->FindNextRecord(i)) != 0)
  {
    const occ::handle<Standard_Transient>& anEntity = stepdat->BoundEntity(i);
    ++aNumber;
    if (aNumber > stepmodel->NbEntities() || stepmodel->Value(aNumber) != anEntity)
    {
      aNumber = stepmodel->Number(anEntity);
    }
    stepmodel->SetIdentLabel(aNumber, stepdat->RecordIdent(i));
  }
}
