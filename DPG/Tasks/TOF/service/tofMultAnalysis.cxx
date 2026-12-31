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
#include "Common/DataModel/FT0Corrected.h"

#include "Framework/AnalysisDataModel.h"
#include "Framework/AnalysisTask.h"
#include "Framework/runDataProcessing.h"

using namespace o2;
using namespace o2::framework;

// Join Collisions with EvSels (contiene foundFT0 / foundFT0Id and TOF mult)
using CollisionsWithTof = soa::Join<aod::Collisions, aod::EvSel, aod::TofMultPerCollision>;

struct TofMultAnalysis {
  HistogramRegistry registry{
    "registry",
    {{"hTofVsFt0Mult", "TOF multiplicity vs FT0 multiplicity;FT0 mult;TOF mult", {HistType::kTH2D, {{2000, 0, 60000}, {2000, 0, 2000}}}},
     {"hTofMult", "TOF multiplicity;TOF mult;entries", {HistType::kTH1D, {{2000, 0, 2000}}}},
     {"hTofMultAcc", "TOF multiplicity corrected;TOF mult/acceptance;entries", {HistType::kTH1D, {{4000, 0, 2000}}}},
     {"hTofAcc", "TOF acceptance;TOF acceptance;entries", {HistType::kTH1D, {{500, 0, 1}}}}}};

  void process(CollisionsWithTof::iterator const& collision, aod::FT0s const& ft0s)
  {
    int multTOF = collision.tofMult();
    float acceptTOF = collision.tofAccept();
    if (acceptTOF < 1E-6) {
      acceptTOF = 1.0;
    }

    if (collision.has_foundFT0() && collision.sel8()) {
      auto ft0 = collision.foundFT0();
      float ft0MultA = 0.f;
      for (const auto amp : ft0.amplitudeA()) {
        ft0MultA += amp;
      }
      float ft0MultC = 0.f;
      for (const auto amp : ft0.amplitudeC()) {
        ft0MultC += amp;
      }
      float ft0Mult = ft0MultA + ft0MultC;

      registry.fill(HIST("hTofAcc"), acceptTOF);
      if (collision.localOrbit() % 16 == 8 && acceptTOF > 1E-6) {
        registry.fill(HIST("hTofVsFt0Mult"), ft0Mult, multTOF);
        registry.fill(HIST("hTofMult"), multTOF);
        registry.fill(HIST("hTofMultAcc"), multTOF / acceptTOF);
      }
    }
  }
};

WorkflowSpec defineDataProcessing(ConfigContext const& cfgc)
{
  return WorkflowSpec{adaptAnalysisTask<TofMultAnalysis>(cfgc)};
}
