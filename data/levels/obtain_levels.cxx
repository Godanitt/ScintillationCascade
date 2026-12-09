#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "Garfield/MediumMagboltz.hh"

namespace fs = std::filesystem;

namespace {

struct Component {
  std::string garfieldName;
  std::string label;
  double fraction = 0.;
};

struct LevelJob {
  std::string outputName;
  std::vector<Component> components;
};

std::string CollisionTypeToString(const int type) {
  switch (type) {
    case 0: return "elastic";
    case 1: return "ionisation";
    case 2: return "attachment";
    case 3: return "inelastic";
    case 4: return "excitation";
    case 5: return "superelastic";
    default: return "unknown";
  }
}

void SetComposition(Garfield::MediumMagboltz& gas,
                    const std::vector<Component>& components) {
  switch (components.size()) {
    case 1:
      gas.SetComposition(components[0].garfieldName, components[0].fraction);
      return;
    case 2:
      gas.SetComposition(components[0].garfieldName, components[0].fraction,
                         components[1].garfieldName, components[1].fraction);
      return;
    case 3:
      gas.SetComposition(components[0].garfieldName, components[0].fraction,
                         components[1].garfieldName, components[1].fraction,
                         components[2].garfieldName, components[2].fraction);
      return;
    default:
      throw std::runtime_error(
          "Level catalogue generation currently supports 1--3 gases.");
  }
}

void ExportAllLevelsCsv(Garfield::MediumMagboltz& gas,
                        const fs::path& outputPath,
                        const std::vector<Component>& components) {
  std::ofstream output(outputPath);
  if (!output) {
    throw std::runtime_error("Cannot open output file: " + outputPath.string());
  }

  output << "level,gas,state_name,type,energy_eV,n_collisions\n";
  output << std::setprecision(12);

  const int nLevels = gas.GetNumberOfLevels();
  for (int level = 0; level < nLevels; ++level) {
    int gasIndex = -1;
    int collisionType = -1;
    double energy = 0.;
    std::string description;
    if (!gas.GetLevel(level, gasIndex, collisionType, description, energy)) {
      continue;
    }

    std::string gasLabel = "unknown";
    if (gasIndex >= 0 && gasIndex < static_cast<int>(components.size())) {
      gasLabel = components[gasIndex].label;
    }

    // Escape double quotes so the CSV remains valid.
    std::string escapedDescription;
    escapedDescription.reserve(description.size());
    for (const char character : description) {
      if (character == '"') escapedDescription += '"';
      escapedDescription += character;
    }

    output << level << ','
           << '"' << gasLabel << "\","
           << '"' << escapedDescription << "\","
           << '"' << CollisionTypeToString(collisionType) << "\","
           << energy << ','
           << gas.GetNumberOfElectronCollisions(level) << '\n';
  }
}

void RunJob(const LevelJob& job, const fs::path& outputDirectory) {
  Garfield::MediumMagboltz gas;
  SetComposition(gas, job.components);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.0);
  gas.SetMaxElectronEnergy(400.0);
  gas.Initialise(true);

  const fs::path outputPath = outputDirectory / job.outputName;
  ExportAllLevelsCsv(gas, outputPath, job.components);
  std::cout << "[hLevels] " << outputPath << " ("
            << gas.GetNumberOfLevels() << " levels)\n";
}

}  // namespace

int main(int argc, char** argv) {
  try {
    const fs::path outputDirectory =
        argc > 1 ? fs::absolute(argv[1]) : fs::current_path();
    fs::create_directories(outputDirectory);

    // The order here must match SetComposition in the simulations.  One
    // catalogue is needed per set/order of active gases, not per percentage.
    const std::vector<LevelJob> jobs = {
        {"Ar_level_data.csv", {{"ar", "Ar", 100.0}}},
        {"Xe_level_data.csv", {{"xe", "Xe", 100.0}}},
        {"Kr_level_data.csv", {{"kr", "Kr", 100.0}}},
        {"Ne_level_data.csv", {{"ne", "Ne", 100.0}}},
        {"He_level_data.csv", {{"he", "He", 100.0}}},
        {"CF4_level_data.csv", {{"cf4", "CF4", 100.0}}},
        {"N2_level_data.csv", {{"n2", "N2", 100.0}}},
        {"iC4H10_level_data.csv", {{"ic4h10", "iC4H10", 100.0}}},
        {"CO2_level_data.csv", {{"co2", "CO2", 100.0}}},
        {"CH4_level_data.csv", {{"ch4", "CH4", 100.0}}},
    };

    for (const auto& job : jobs) RunJob(job, outputDirectory);
    std::cout << "[hLevels] Generated " << jobs.size()
              << " catalogues in " << outputDirectory << '\n';
    return 0;
  } catch (const std::exception& exception) {
    std::cerr << "[hLevels] ERROR: " << exception.what() << '\n';
    return 1;
  }
}
