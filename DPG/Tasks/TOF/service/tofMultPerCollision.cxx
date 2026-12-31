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

/// \file tofMultAnalysis.cxx
/// \brief Task to analyze TOF multiplicity per collision together with FT0
/// \author Your Name <your.email@cern.ch>

#include "TofMultPerCollision.h"

#include "Common/DataModel/EventSelection.h"

#include "Framework/AnalysisDataModel.h"
#include "Framework/AnalysisTask.h"
#include "Framework/runDataProcessing.h"
#include "TOFWorkflowUtils/DataModel.h"
#include <CommonConstants/LHCConstants.h>

using namespace o2;
using namespace o2::framework;

// Join Collisions with EvSels (contiene foundFT0 / foundFT0)
using CollisionsWithEvSel = soa::Join<aod::Collisions, aod::EvSel>;

struct TofMultPerCollision {
  Produces<aod::TofMultPerCollision> tofMultTable;

  HistogramRegistry registry{
    "registry",
    {{"hChecker", "TOF checker (only first bin should be filled", {HistType::kTH1D, {{10, 0, 10}}}},
     {"hMultDistr1", "TOF hit time distribution, 3 < (TOF mult)_{0} < 10; BC_{shift}; (TOF mult)_{shift}/(TOF mult)_{0}", {HistType::kTH2D, {{40, -20, 20}, {400, 0, 4}}}},
     {"hMultDistr2", "TOF hit time distribution, 10 < (TOF mult)_{0} < 25; BC_{shift}; (TOF mult)_{shift}/(TOF mult)_{0}", {HistType::kTH2D, {{40, -20, 20}, {400, 0, 4}}}},
     {"hMultDistr3", "TOF hit time distribution, 25 < (TOF mult)_{0} < 50; BC_{shift}; (TOF mult)_{shift}/(TOF mult)_{0}", {HistType::kTH2D, {{40, -20, 20}, {400, 0, 4}}}},
     {"hMultDistr4", "TOF hit time distribution, 50 < (TOF mult)_{0} < 100; BC_{shift}; (TOF mult)_{shift}/(TOF mult)_{0}", {HistType::kTH2D, {{40, -20, 20}, {400, 0, 4}}}},
     {"hMultDistr5", "TOF hit time distribution, 100 < (TOF mult)_{0}; BC_{shift}; (TOF mult)_{shift}/(TOF mult)_{0}", {HistType::kTH2D, {{40, -20, 20}, {100, 0, 2}}}},
     {"hOrbit", "iOrbit=16;BC in TF;TOF mult", {HistType::kTH1F, {{3564, 28512, 32076}}}},
     {"hOrbit2", "iOrbit=16 (clusterization);BC in TF;TOF mult", {HistType::kTH1F, {{3564, 28512, 32076}}}},
     {"hAlignementFO", "TOF check alignemnt with FT0 (orbit full); BC_{shift}; <TOF mult>", {HistType::kTProfile, {{40, -20, 20}}}},
     {"hAlignementCO", "TOF check alignemnt with FT0 (orbit compressed); BC_{shift}; <TOF mult>", {HistType::kTProfile, {{40, -20, 20}}}}}};

  void process(CollisionsWithEvSel const& collisions,
               aod::BCs const& bcs,
               aod::TOFMultAndAccept const& tofTable)
  {
    const int maxBCinTF = o2::constants::lhc::LHCMaxBunches * 128;

    uint64_t startingBC = 0;

    int ntf = 0;
    std::vector<uint64_t> startBC;
    std::vector<int> orderBC;
    std::vector<float> acceptance;

    const float normAccept = 1. / 65535;
    const auto& row = tofTable.iteratorAt(0);
    auto const& multVec = row.tofMultPerBC();
    int nrowBegin = multVec.size() * 3 / o2::constants::lhc::LHCMaxBunches;
    LOG(info) << "number of orbits per TF found by TOF " << nrowBegin / 3 << " corresponding to " << nrowBegin << " TOF readout windows";
    registry.fill(HIST("hChecker"), 0);

    if (!nrowBegin) {
      nrowBegin = 1;
      registry.fill(HIST("hChecker"), 1);
    }

    static bool isSkimmed = false;

    for (const auto& row : tofTable) {
      startingBC = row.startingOrbitTOF();
      startingBC *= o2::constants::lhc::LHCMaxBunches;
      startBC.push_back(startingBC);
      orderBC.push_back(ntf);
      // check if skimmed or full
      auto const& multVec = row.tofMultPerBC();
      int nrow = multVec.size() * 3 / o2::constants::lhc::LHCMaxBunches;
      if (nrow != nrowBegin) {
        LOG(warning) << "nrow for TOF changed? from " << nrowBegin << " to " << nrow;
        registry.fill(HIST("hChecker"), 2);
      }

      auto acceptVec = row.tofAcceptPerROW();
      int nrowFilled = acceptVec.size();

      if (nrowFilled < nrow) { // skimmed
        if (!isSkimmed) {
          LOG(info) << "skimmed data as seen by TOF";
        }
        isSkimmed = true;
      }
      float av_acceptance = 0;

      if (acceptVec.size()) {
        for (const auto& a : acceptVec) { // average within TF since cluster alignemnt with respect ROW is not guaranteed after calibrations
          av_acceptance += a * normAccept;
        }
        av_acceptance /= acceptVec.size();
      }
      acceptance.push_back(av_acceptance);
      ntf++;
    }

    std::sort(orderBC.begin(), orderBC.end(),
              [&](size_t a, size_t b) { return startBC[a] < startBC[b]; });

    // clusterize close BCs
    int tfWritten = -1; // to be filled
    double integral = registry.get<TH1>(HIST("hOrbit"))->Integral();
    if (integral > 0) {
      tfWritten = -2; // already filled
    }

    std::vector<std::vector<uint16_t>> multVecClus;
    for (int j = 0; j < ntf; j++) {
      auto rowTOF = tofTable.iteratorAt(j);
      auto multVec = rowTOF.tofMultPerBC();

      multVecClus.push_back(std::vector<uint16_t>(multVec.size(), 0));

      for (int i = 0; i < multVec.size(); i++) {
        int goahead = 0;

        uint8_t localROW = i * 3 / o2::constants::lhc::LHCMaxBunches;
        uint8_t localOrbit = localROW / 3;

        if ((tfWritten == -1 || tfWritten == j) && ((localOrbit % 16) == 8)) {
          if (tfWritten == -1 && multVec[i] > 0) {
            tfWritten = j;
            LOG(info) << "TOF TF written for orbit 8 = " << j;
          }
          registry.fill(HIST("hOrbit"), i, multVec[i]);
        }

        uint16_t current = multVec[i] > 2 ? multVec[i] : 0; // if lower than 3 set to zero
        multVecClus[j][i] = current;

        // check next BC
        if (i + 2 > multVec.size()) {
          break;
        }

        uint16_t next = multVec[i + 1] > 2 ? multVec[i + 1] : 0;
        float threshold = current * 0.15 + sqrt(current * 1.) * 3;
        if (threshold > current) {
          threshold = current;
        }
        if (threshold > next) { // add next mult to this
          multVecClus[j][i] += next;
          goahead++; // next BC should be empty -> skip it
          if (tfWritten == j && ((localOrbit % 16) == 8)) {
            registry.fill(HIST("hOrbit"), i + 1, next);
          }
        }

        if (i + 3 > multVec.size()) {
          break;
        }

        uint16_t next2 = multVec[i + 2] > 2 ? multVec[i + 2] : 0;
        threshold = next * 0.15 + sqrt(next * 1.) * 3;
        if (threshold > next) {
          threshold = next;
        }
        if (goahead && threshold > next2) { // add next mult to this
          multVecClus[j][i] += next2;
          goahead++; // next BC should be empty -> skip it
          if (tfWritten == j && ((localOrbit % 16) == 8)) {
            registry.fill(HIST("hOrbit"), i + 2, next2);
          }
        }

        if (tfWritten == j && ((localOrbit % 16) == 8)) {
          registry.fill(HIST("hOrbit2"), i, multVecClus[j][i]);
        }

        i += goahead;
      }
    }

    for (const auto& collision : collisions) {
      // Verifica che la collisione abbia un BC associato
      if (!collision.has_bc()) {
        continue;
      }

      uint64_t globalBC = collision.bc().globalBC();

      int tf = 0;
      // find TF from global BC
      while (tf < ntf && globalBC > startBC[orderBC[tf]]) {
        tf++;
      }
      if (tf > 0)
        tf--;

      int localBC = globalBC - startBC[orderBC[tf]];
      uint8_t localROW = localBC * 3 / o2::constants::lhc::LHCMaxBunches;
      uint8_t localOrbit = localROW / 3;
      auto rowTOF = tofTable.iteratorAt(orderBC[tf]);
      auto multVec = rowTOF.tofMultPerBC();

      uint16_t multTOF = 0;
      if (localBC < 0) {
        LOG(warning) << "localBC out of range (lower than 0) with " << localBC << " - TF structure doesn't match";
        registry.fill(HIST("hChecker"), 3);
      } else if (localBC > maxBCinTF) {
        LOG(warning) << "localBC out of range (over the maximum) with " << localBC << " - TF structure doesn't match";
        registry.fill(HIST("hChecker"), 4);
      } else {
        multTOF = multVec[localBC];
      }

      uint16_t multTOFclu = multVecClus[orderBC[tf]][localBC]; // multTOF;
      uint16_t multBefore = 0;
      for (int beforeBC = localBC - 4; beforeBC < localBC; beforeBC++) {
        if (beforeBC < 0) {
          continue;
        }
        multBefore += multVec[beforeBC];
      }
      uint16_t multAfter = 0;
      for (int afterBC = localBC + 4; afterBC > localBC; afterBC--) {
        if (afterBC >= multVec.size()) {
          continue;
        }
        multAfter += multVec[afterBC];
      }

      if (collision.has_foundFT0() && collision.sel8()) { // if there is FT0 candidate it is probabily a collision
        for (int bcshift = -20; bcshift < 20; bcshift++) {
          if (localBC + bcshift < 0 || localBC + bcshift >= multVec.size()) {
            continue;
          }

          if ((localOrbit % 16) == 8) {
            registry.fill(HIST("hAlignementFO"), bcshift, multVec[localBC + bcshift]);
          } else {
            registry.fill(HIST("hAlignementCO"), bcshift, multVec[localBC + bcshift]);
          }
          if (multTOF > 100) {
            registry.fill(HIST("hMultDistr5"), bcshift, multVec[localBC + bcshift] * 1. / multTOF);
          } else if (multTOF > 50) {
            registry.fill(HIST("hMultDistr4"), bcshift, multVec[localBC + bcshift] * 1. / multTOF);
          } else if (multTOF > 25) {
            registry.fill(HIST("hMultDistr3"), bcshift, multVec[localBC + bcshift] * 1. / multTOF);
          } else if (multTOF > 10) {
            registry.fill(HIST("hMultDistr2"), bcshift, multVec[localBC + bcshift] * 1. / multTOF);
          } else if (multTOF > 3) {
            registry.fill(HIST("hMultDistr1"), bcshift, multVec[localBC + bcshift] * 1. / multTOF);
          }
        }
      }

      //      printf("global BC = %lu - TOF mult = %d\n",globalBC,multTOF);
      int acceptIndex = orderBC[tf];
      tofMultTable(collision.globalIndex(), multTOF, multTOFclu, multBefore, multAfter, acceptance[acceptIndex], localOrbit);
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{
    adaptAnalysisTask<TofMultPerCollision>(cfgc)};
}
