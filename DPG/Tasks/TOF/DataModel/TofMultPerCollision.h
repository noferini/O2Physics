// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

/// \file TofMultPerCollision.h
/// \brief Data model for TOF multiplicity per collision
/// \author Your Name <your.email@cern.ch>

#ifndef DPG_TASKS_TOF_DATAMODEL_TOFMULTPERCOLLISION_H_
#define DPG_TASKS_TOF_DATAMODEL_TOFMULTPERCOLLISION_H_

#include "Framework/ASoA.h"
#include "Framework/AnalysisDataModel.h"

namespace o2::aod
{
namespace tofmultcol
{
// Collision index
DECLARE_SOA_INDEX_COLUMN(Collision, collision);
// TOF multiplicity
DECLARE_SOA_COLUMN(TofMult, tofMult, int);
// TOF multiplicity estimator based on clusterization
DECLARE_SOA_COLUMN(TofMultClus, tofMultClus, int);
// TOF multiplicity estimator based on clusterization before the collision (4 BCs)
DECLARE_SOA_COLUMN(TofMultClusB, tofMultClusB, int);
// TOF multiplicity estimator based on clusterization after the collision (4 BCs)
DECLARE_SOA_COLUMN(TofMultClusA, tofMultClusA, int);
// TOF acceptance (float)
DECLARE_SOA_COLUMN(TofAccept, tofAccept, float);
// TOF acceptance (float)
DECLARE_SOA_COLUMN(LocalOrbit, localOrbit, uint8_t);
} // namespace tofmultcol

DECLARE_SOA_TABLE(TofMultPerCollision, "AOD", "TOFMULTPERCOL",
                  tofmultcol::CollisionId,
                  tofmultcol::TofMult,
                  tofmultcol::TofMultClus,
                  tofmultcol::TofMultClusB,
                  tofmultcol::TofMultClusA,
                  tofmultcol::TofAccept,
                  tofmultcol::LocalOrbit);
} // namespace o2::aod

#endif // DPG_TASKS_TOF_DATAMODEL_TOFMULTPERCOLLISION_H_
