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

#include "MACE/Detector/Description/Accelerator.h++"
#include "MACE/Detector/Description/ECAL.h++"
#include "MACE/Detector/Description/Target.h++"
#include "MACE/PhaseI/Detector/Description/UsePhaseIDefault.h++"

#include "Mustard/IO/Print.h++"
#include "Mustard/Utility/LiteralUnit.h++"

namespace MACE::PhaseI::Detector::Description {

auto UsePhaseIDefault() -> void {
    using namespace Mustard::LiteralUnit::Length;
    using namespace Mustard::LiteralUnit::Time;
    using namespace Mustard::LiteralUnit::Energy;
    namespace MACE = MACE::Detector::Description;

    { // set accelerator up/downstream length to a random equal value
        auto& accelerator{MACE::Accelerator::Instance()};
        accelerator.MaxPotentialPosition(0);
        accelerator.AccelerateFieldLength(2);
        accelerator.DecelerateFieldLength(2);
    }
    { // Use cylinder target
        auto& target{MACE::Target::Instance()};
        target.ShapeType(MACE::Target::TargetShapeType::Cylinder);
        target.FormationProbability(0);
    }
    { // bigger windows for ECAL
        auto& ecal{MACE::ECAL::Instance()};
        ecal.InnerRadius(260_mm);
        ecal.CrystalHypotenuse(280_mm);
        ecal.UpstreamWindowRadius(104_mm);
        ecal.DownstreamWindowRadius(104_mm);
        // Calibration factors per module type (typeID): {a, {U, V}}.
        // Module ADC = a * PE; cluster incident energy = U * (sum of module ADC) + V.
        // a in MeV/PE, U dimensionless, V in MeV.
        // 15X0 (matches CrystalHypotenuse 280 mm above)
        ecal.GammaCalibrationFactors({
            {0.008616379, {1.006159, -0.0657473}},
            {0.006234402, {1.006159, -0.0657473}},
            {0.007005732, {1.006159, -0.0657473}},
            {0.007315685, {1.006159, -0.0657473}},
            {0.007907911, {1.006159, -0.0657473}},
            {0.007891944, {1.006159, -0.0657473}},
            {0.008279278, {1.006159, -0.0657473}},
            {0.008239263, {1.006159, -0.0657473}},
            {0.008168921, {1.006159, -0.0657473}},
            {0.008198427, {1.006159, -0.0657473}},
        });
        ecal.EplusCalibrationFactors({
            {0.008199221, {1.054402, -1.000964}},
            {0.005932178, {1.054402, -1.000964}},
            {0.006839211, {1.054402, -1.000964}},
            {0.007088258, {1.054402, -1.000964}},
            {0.007548416, {1.054402, -1.000964}},
            {0.007818886, {1.054402, -1.000964}},
            {0.007895189, {1.054402, -1.000964}},
            {0.007954554, {1.054402, -1.000964}},
            {0.007858511, {1.054402, -1.000964}},
            {0.00794018, {1.054402, -1.000964}},
        });
        // 10X0
        // ecal.GammaCalibrationFactors({
        //     {0.007099274, {1.092405, -2.720044}},
        //     {0.004196317, {1.092405, -2.720044}},
        //     {0.004810289, {1.092405, -2.720044}},
        //     {0.004973412, {1.092405, -2.720044}},
        //     {0.005474893, {1.092405, -2.720044}},
        //     {0.005435845, {1.092405, -2.720044}},
        //     {0.005714323, {1.092405, -2.720044}},
        //     {0.005575075, {1.092405, -2.720044}},
        //     {0.005717494, {1.092405, -2.720044}},
        //     {0.00578349, {1.092405, -2.720044}},
        // });
        // ecal.EplusCalibrationFactors({
        //     {0.006741987, {1.134397, -3.660865}},
        //     {0.004070066, {1.134397, -3.660865}},
        //     {0.00467928, {1.134397, -3.660865}},
        //     {0.004823309, {1.134397, -3.660865}},
        //     {0.005223985, {1.134397, -3.660865}},
        //     {0.005407067, {1.134397, -3.660865}},
        //     {0.005447736, {1.134397, -3.660865}},
        //     {0.005520118, {1.134397, -3.660865}},
        //     {0.005372196, {1.134397, -3.660865}},
        //     {0.005461143, {1.134397, -3.660865}},
        // });
        // 8X0
        // ecal.GammaCalibrationFactors({
        //     {0.01325209, {1.104619, -5.236363}},
        //     {0.005004898, {1.104619, -5.236363}},
        //     {0.005987897, {1.104619, -5.236363}},
        //     {0.006258405, {1.104619, -5.236363}},
        //     {0.006771947, {1.104619, -5.236363}},
        //     {0.006822709, {1.104619, -5.236363}},
        //     {0.007036474, {1.104619, -5.236363}},
        //     {0.007161586, {1.104619, -5.236363}},
        //     {0.006967165, {1.104619, -5.236363}},
        //     {0.00719774, {1.104619, -5.236363}},
        // });
        // ecal.EplusCalibrationFactors({
        //     {0.01168208, {1.189531, -5.640087}},
        //     {0.004980918, {1.189531, -5.640087}},
        //     {0.005715503, {1.189531, -5.640087}},
        //     {0.006020859, {1.189531, -5.640087}},
        //     {0.006396715, {1.189531, -5.640087}},
        //     {0.006498983, {1.189531, -5.640087}},
        //     {0.006680543, {1.189531, -5.640087}},
        //     {0.006586284, {1.189531, -5.640087}},
        //     {0.006714695, {1.189531, -5.640087}},
        //     {0.006585703, {1.189531, -5.640087}},
        // });
    }
    Mustard::MasterPrintLn("Default detector description settings for Phase-I applied.");
}

} // namespace MACE::PhaseI::Detector::Description
