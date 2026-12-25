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

#pragma once

#include "MACE/Data/SimHit.h++"
#include "MACE/Detector/Description/ECAL.h++"
#include "MACE/Reconstruction/ECALClustering/ClusteringBySeed.h++"

#include "Mustard/Data/Tuple.h++"

#include "CLHEP/Vector/ThreeVector.h"

#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

namespace MACE::inline Reconstruction::ECALClustering {

struct ClusterTuple {
    double energy{};
    double calibratedEnergy{};
    int peCount{};
    double adc{};
    Mustard::Vector3D weightedPosition{};
    Mustard::Vector3D position{};
};

/// @brief Reconstruct the cluster around a seed module.
/// @param calibrationFactors Per-type calibration factors {a, {U, V}}. Give together with
///        moduleADC and useOpticalResponse = true to select modules by ADC; otherwise nullptr.
/// @param moduleADC Module ADC (in energy units) keyed by moduleID. Modules missing from
///        this map are treated as having no signal and are not selected.
/// @throw std::invalid_argument if only one of calibrationFactors and moduleADC is given,
///        or if they are given with useOpticalResponse = false.
inline auto Reconstructing(int seedID,
                           const std::vector<MACE::Detector::Description::ECAL::ArrayInformation::Module>& moduleList,
                           const std::unordered_map<int, std::shared_ptr<Mustard::Data::Tuple<Data::ECALSimHit>>>& hitDict,
                           double energyThreshold,
                           bool useOpticalResponse = false,
                           int peCountThreshold = 0,
                           const std::vector<std::pair<double, muc::array2d>>* calibrationFactors = nullptr,
                           const std::unordered_map<int, double>* moduleADC = nullptr) -> ClusterTuple;

} // namespace MACE::inline Reconstruction::ECALClustering

#include "MACE/Reconstruction/ECALClustering/Reconstructing.inl"
