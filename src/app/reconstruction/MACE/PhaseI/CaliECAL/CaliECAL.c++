// -*- C++ -*-
//
// Copyright (C) 2020-2025  MACESW developers
//
// This file is part of MACESW, Muonium-to-Antimuonium Conversion Experiment
// offline software.
//
// MACESW is free software: you can redistribute it and/or modify it under the
// terms of the GNU General Public License as published by the Free Software
// Foundation, either version 3 of the License, or (at your option) any later
// version.
//
// MACESW is distributed in the hope that it will be useful, but WITHOUT ANY
// WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
// A PARTICULAR PURPOSE. See the GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License along with
// MACESW. If not, see <https://www.gnu.org/licenses/>.

#include "MACE/Data/SimHit.h++"
#include "MACE/Data/SimVertex.h++"
#include "MACE/Detector/Description/ECAL.h++"
#include "MACE/PhaseI/CaliECAL/CaliECAL.h++"
#include "MACE/PhaseI/Detector/Description/UsePhaseIDefault.h++"
#include "MACE/Reconstruction/ECALClustering/Reconstructing.h++"

#include "Mustard/CLI/MonteCarloCLI.h++"
#include "Mustard/CLI/Module/DetectorDescriptionModule.h++"
#include "Mustard/Data/Output.h++"
#include "Mustard/Data/SeqProcessor.h++"
#include "Mustard/Data/Tuple.h++"
#include "Mustard/Detector/Description/DescriptionIO.h++"
#include "Mustard/Env/BasicEnv.h++"
#include "Mustard/IO/File.h++"
#include "Mustard/IO/PrettyLog.h++"
#include "Mustard/Parallel/ProcessSpecificPath.h++"
#include "Mustard/Utility/LiteralUnit.h++"
#include "Mustard/Utility/MathConstant.h++"
#include "Mustard/Utility/UseXoshiro.h++"

#include "CLHEP/Vector/ThreeVector.h"

#include "ROOT/RDataFrame.hxx"
#include "TFile.h"
#include "TRandom.h"
#include "TTree.h"

#include "fmt/format.h"

#include <algorithm>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace MACE::PhaseI::CaliECAL {

CaliECAL::CaliECAL() :
    Subprogram{"CaliECAL", "Electromagnetic calorimeter (ECAL) event reconstruction for calibration in PhaseI."} {}

using namespace Mustard::LiteralUnit;
using namespace Mustard::MathConstant;
using namespace std::literals;

auto CaliECAL::Main(int argc, char* argv[]) const -> int {
    Mustard::CLI::MonteCarloCLI<Mustard::CLI::DetectorDescriptionModule<MACE::Detector::Description::ECAL>> cli;
    cli->add_argument("input").help("Input file path(s).").nargs(argparse::nargs_pattern::at_least_one);
    cli->add_argument("-p", "--input-primary-vertex-tree").help("Input primary vertex tree name.").default_value("G4Run0/SimPrimaryVertex"s).required().nargs(1);
    cli->add_argument("-t", "--input-ecal-hit-tree").help("Input ECAL hit tree name.").default_value("G4Run0/ECALSimHit"s).required().nargs(1);
    cli->add_argument("-o", "--output").help("Output file path.").required().nargs(1);
    cli->add_argument("-r", "--output-tree").help("Output tree name.").default_value("G4Run0/CaliECAL"s).required().nargs(1);
    cli->add_argument("-m", "--output-mode").help("Output file creation mode.").default_value("NEW"s).required().nargs(1);
    cli->add_argument("-e", "--energy-threshold").help("Per-module energy threshold for clustering. Applied to the module ADC when calibration factors are used (--optics with e+ or gamma primary), otherwise to the true Edep.").default_value(50_keV).required().nargs(1).scan<'g', double>();
    cli->add_argument("-c", "--pe-count-threshold").help("Per-module photoelectron threshold for clustering, applied to the true PE. Used with --optics only when no calibration factors apply.").default_value(3).required().nargs(1).scan<'i', int>();
    cli->add_argument("--optics").help("Use optical response.").flag();
    cli->add_argument("--pe-noise").help("Gaussian sigma (in photoelectrons) of the per-module noise added before ADC conversion (with --optics, e+ or gamma primary only).").default_value(50.).required().nargs(1).scan<'g', double>();

    Mustard::Env::BasicEnv env{argc, argv, cli};
    Mustard::UseXoshiro<256> random{cli};
    Detector::Description::UsePhaseIDefault();
    cli.DetectorDescriptionIOIfFlagged();

    const auto& ecal{MACE::Detector::Description::ECAL::Instance()};
    const auto& moduleList{ecal.Array().moduleList};
    const auto& gammaCalibrationFactor{ecal.GammaCalibrationFactors()};
    const auto& eplusCalibrationFactor{ecal.EplusCalibrationFactors()};
    const auto useOptics{cli["--optics"] == true};
    const auto peNoiseSigma{cli->get<double>("--pe-noise")};
    const auto energyThreshold{cli->get<double>("--energy-threshold")};
    const auto peCountThreshold{cli->get<int>("--pe-count-threshold")};

    if (useOptics) {
        int nModuleType{};
        for (auto&& module : moduleList) {
            nModuleType = std::max(nModuleType, module.typeID + 1);
        }
        const auto checkFactorSize{[&](const auto& factors, std::string_view name) {
            if (std::ssize(factors) != nModuleType) {
                Mustard::Throw<std::runtime_error>(fmt::format("ECAL {} has {} entries, but the ECAL geometry has {} module types", name, std::ssize(factors), nModuleType));
            }
        }};
        checkFactorSize(gammaCalibrationFactor, "GammaCalibrationFactors");
        checkFactorSize(eplusCalibrationFactor, "EplusCalibrationFactors");
    }
    std::unordered_set<int> warnedPDGID;

    using ECALEnergy = Mustard::Data::TupleModel<
        Mustard::Data::Value<double, "Edep", "True energy deposition summed over the selected cluster modules (selected by module ADC with --optics for e+ or gamma primary, otherwise by Edep)">,
        Mustard::Data::Value<double, "Eexp", "Calibrated incident energy of the cluster, U * ADC + V, in MeV (with --optics, e+ or gamma primary only)">,
        Mustard::Data::Value<int, "PE", "True photoelectron count summed over the selected cluster modules (with --optics; selected by module ADC for e+ or gamma primary, otherwise by Edep and --pe-count-threshold)">,
        Mustard::Data::Value<double, "ADC", "Sum of the module ADC (a * noise-smeared PE) over the selected cluster modules, in MeV (with --optics, e+ or gamma primary only)">,
        // Mustard::Data::Value<double, "t", "Time of the track">,
        Mustard::Data::Value<muc::array3f, "Position", "Edep-weighted centroid of the selected cluster modules, on the unit-radius ECAL mesh (dimensionless)">,
        Mustard::Data::Value<double, "cosTheta", "Cosine of the angle between the cluster position and the primary momentum">,
        Mustard::Data::Value<double, "theta", "Angle between the cluster position and the primary momentum">>;

    auto selectCalibrationFactor = [&](int pdgID) -> const std::vector<std::pair<double, muc::array2d>>* {
        if (not useOptics) {
            return nullptr;
        }
        if (pdgID == -11) {
            return &eplusCalibrationFactor;
        }
        if (pdgID == 22) {
            return &gammaCalibrationFactor;
        }
        if (warnedPDGID.insert(pdgID).second) {
            Mustard::PrintWarning(fmt::format("No ECAL calibration factors for primary PDGID {}, ADC and Eexp are left as 0", pdgID));
        }
        return nullptr;
    };

    auto createEnergyTuple = [&](int seedModule,
                                 const std::unordered_map<int, std::shared_ptr<Mustard::Data::Tuple<Data::ECALSimHit>>>& hitDict,
                                 const CLHEP::Hep3Vector& truthHitMomentum,
                                 const std::vector<std::pair<double, muc::array2d>>* calibrationFactor,
                                 const std::unordered_map<int, double>* moduleADC) -> std::optional<Mustard::Data::Tuple<ECALEnergy>> {
        Mustard::Data::Tuple<ECALEnergy> energyTuple;

        const auto cluster{ECALClustering::Reconstructing(seedModule, moduleList, hitDict, energyThreshold, useOptics, peCountThreshold, calibrationFactor, moduleADC)};
        // Skip clusters with no module above threshold (the cluster position would be a zero vector)
        if (cluster.energy == 0) {
            return std::nullopt;
        }

        Get<"Edep">(energyTuple) = cluster.energy;
        Get<"Eexp">(energyTuple) = cluster.calibratedEnergy;
        Get<"PE">(energyTuple) = cluster.peCount;
        Get<"ADC">(energyTuple) = cluster.adc;
        Get<"Position">(energyTuple) = cluster.position;
        Get<"cosTheta">(energyTuple) = cluster.position.cosTheta(truthHitMomentum);
        Get<"theta">(energyTuple) = cluster.position.theta(truthHitMomentum);

        return energyTuple;
    };

    ROOT::RDataFrame primaryData{cli->get("--input-primary-vertex-tree"), cli->get<std::vector<std::string>>("input")};
    ROOT::RDataFrame inputData{cli->get("--input-ecal-hit-tree"), cli->get<std::vector<std::string>>("input")};
    Mustard::ProcessSpecificFile<TFile> outputFile{cli->get("--output"), cli->get("--output-mode")};
    Mustard::Data::Output<ECALEnergy> reconEnergy{cli->get("--output-tree")};
    Mustard::Data::SeqProcessor processor;

    processor.Process<Data::SimPrimaryVertex, Data::ECALSimHit>(
        {primaryData, inputData}, int{}, "EvtID",
        [&](auto&& primary, auto&& event) {
            muc::timsort(event,
                         [](auto&& hit1, auto&& hit2) {
                             return Get<"Edep">(*hit1) > Get<"Edep">(*hit2);
                         });

            std::unordered_map<int, std::shared_ptr<Mustard::Data::Tuple<Data::ECALSimHit>>> hitDict;
            std::vector<int> potentialSeedModule;
            muc::array3f primaryMomentum{};
            CLHEP::Hep3Vector truthHitMomentum{};

            for (auto&& hit : event) {
                if (useOptics and Get<"nOptPho">(*hit) < 0) {
                    Mustard::Throw<std::runtime_error>("ECAL hit has no optical photon count (nOptPho < 0). The input was simulated without optical response; drop --optics");
                }
                hitDict.try_emplace(Get<"ModID">(*hit), hit);
                potentialSeedModule.emplace_back(Get<"ModID">(*hit));
            }

            if (primary.size() != 1) {
                Mustard::PrintError(fmt::format("Unexpected number ({}) of primary vertices", primary.size()));
                return;
            }
            primaryMomentum = Get<"p0">(*primary.front());
            truthHitMomentum.set(primaryMomentum.at(0),
                                 primaryMomentum.at(1),
                                 primaryMomentum.at(2));

            if (potentialSeedModule.empty()) {
                return;
            }

            const auto* calibrationFactor{selectCalibrationFactor(Get<"PDGID">(*primary.front()))};
            // Seed: the module with the largest Edep, or the largest ADC when calibration factors are used
            auto seedModule{potentialSeedModule.front()};
            std::unordered_map<int, double> moduleADC;
            if (calibrationFactor != nullptr) {
                // Module ADC = a * (PE smeared by the per-module noise), in MeV
                auto maxADC{-std::numeric_limits<double>::infinity()};
                for (auto&& moduleID : potentialSeedModule) {
                    if (moduleADC.contains(moduleID)) {
                        continue;
                    }
                    const auto a{calibrationFactor->at(moduleList.at(moduleID).typeID).first};
                    const auto adc{a * gRandom->Gaus(Get<"nOptPho">(*hitDict.at(moduleID)), peNoiseSigma)};
                    moduleADC.emplace(moduleID, adc);
                    if (adc > maxADC) {
                        maxADC = adc;
                        seedModule = moduleID;
                    }
                }
            }

            auto energyTuple{createEnergyTuple(seedModule, hitDict, truthHitMomentum,
                                               calibrationFactor, calibrationFactor != nullptr ? &moduleADC : nullptr)};
            if (not energyTuple) {
                return;
            }

            reconEnergy.Fill(std::move(*energyTuple));
        });
    reconEnergy.Write();

    return EXIT_SUCCESS;
}

} // namespace MACE::PhaseI::CaliECAL
