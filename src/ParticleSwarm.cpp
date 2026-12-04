/**************************************************************************************************************************************************************

Particle Swarm Optimization (PSO) applies concepts of social behavior to solve optimization problems. The PSO algorithm starts with a 'swarm' of particles
(solutions) and "flies" this population through the design space in search of the optimal solution. At each iteration, a given particle uses it's own prior
best solution (cognitive behavior) along with the current best solution of all particles (social behavior) to decide where to go next.

**************************************************************************************************************************************************************/

// Include the class header
#include "ParticleSwarm.h"
#include "LevenbergAlgorithm.h"

// Include custom classes
#include "ReadUtility.h"                                                         // ConfigFile, for reading the BeginParticleSwarm block of the input file

// Include C++ classes
#include <cmath>                                                                 // std::abs and std::isfinite
#include <cstdio>                                                                // std::FILE, for the shared output writers
#include <memory>                                                                // std::unique_ptr, for the quad trees
#include <format>                                                                // std::format, for writing checkpoints and messages
#include <fstream>                                                               // std::ifstream and std::ofstream, for checkpoint files
#include <functional>                                                            // std::ranges::greater and std::ranges::less
#include <limits>                                                                // std::numeric_limits
#include <numeric>                                                               // std::iota
#include <ranges>                                                                // std::ranges algorithms
#include <span>                                                                  // std::span, for the values on a checkpoint line
#include <string_view>                                                           // std::string_view, for the checkpoint constants
#include <type_traits>                                                           // std::remove_reference_t, for reducing per-particle vectors
#include <utility>                                                               // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants

The swarm is checkpointed to one file per generation, OstPsoGeneration_<g>.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so that
a restored swarm is identical to the swarm that was checkpointed. The shared reading, writing and file handling functions are in ReadUtility, WriteUtility2
and Utility.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();          // Objective of an alternative that has not been solved
constexpr int kCheckpointVersion = 1;                                             // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstPsoGeneration_";                 // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";                        // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichParticleSwarmCheckpoint"; // First keyword of every checkpoint file
constexpr std::string_view kOutputFile = "OstOutput0.txt";                   // Output file of the primary worker

// Path of the checkpoint file of a generation
std::filesystem::path CheckpointPath(int generation) {
    return NumberedFilePath(kCheckpointStem, generation, kCheckpointExtension);
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Initializes the swarm. First, all parameters are assigned default values and then the user input file is checked for overriding values.
**************************************************************************************************************************************************************/
ParticleSwarm::ParticleSwarm() {

    // Read the input file into memory
    ConfigFile config(GetInFileName(), "ParticleSwarm::CTOR");

    // Read the particle swarm settings, if the input file has a BeginParticleSwarm block
    if (config.Check("BeginParticleSwarm")) {
        // Check that the block is closed, then return to its start
        config.Find("EndParticleSwarm");
        config.Rewind();
        config.Find("BeginParticleSwarm");

        // Read each line of the block. A setting that cannot be read keeps its default value.
        for (std::string line = config.Next(); !Contains(line, "EndParticleSwarm"); line = config.Next()) {

            if (Contains(line, "SwarmSize")) {
                // Set the swarm size
                ReadFieldValue(line, 1, m_SwarmSize);
            }
            else if (Contains(line, "NumGenerations")) {
                // Set the number of generations
                ReadFieldValue(line, 1, m_NumGenerationsMaximum);
            }
            else if (Contains(line, "ConstrictionFactor")) {
                // Set the constriction factor
                ReadFieldValue(line, 1, m_Constriction);
            }
            else if (Contains(line, "CognitiveParam")) {
                // Set the cognitive weight
                ReadFieldValue(line, 1, m_Cognitive);
            }
            else if (Contains(line, "SocialParam")) {
                // Set the social weight
                ReadFieldValue(line, 1, m_Social);
            }
            else if (Contains(line, "InertiaWeight")) {
                // Set the inertia weight
                ReadFieldValue(line, 1, m_Inertia);
            }
            else if (Contains(line, "InertiaReductionRate")) {
                // Set the inertia reduction rate, or flag linear reduction to zero
                if (ToLower(Field(line, 1)) == "linear") { m_bLinearInertiaReduction = true; }
                else { ReadFieldValue(line, 1, m_InertiaReductionRate); }
            }
            else if (Contains(line, "InitPopulationMethod")) {
                // Set the initialization method. An unknown name keeps the default method.
                if (const std::optional<int> initType = PopInitTypeFromName(ToLower(Field(line, 1)))) { m_InitType = *initType; }
            }
            else if (Contains(line, "ConvergenceVal")) {
                // Set the convergence value
                ReadFieldValue(line, 1, m_StopVal);
            }
        }
    }
    else {
        // The particle swarm algorithm has been specified but there is no input block. Log an error.
        LogError(ERR_FILE_IO, "Using default algorithm setup.");
    }

    // Perform setup checks of the configuration file
    // Check that the swarm size is greater than zero
    if (m_SwarmSize <= 0) {
        LogError(ERR_FILE_IO, "Invalid swarm size");
        ExitProgram(1);
    }

    // Check that the number of generations is greater than zero
    if (m_NumGenerationsMaximum <= 0) {
        LogError(ERR_FILE_IO, "Invalid number of generations");
        ExitProgram(1);
    }

    // Remember the starting inertia weight so that it can be reduced each generation and restored afterwards
    m_InertiaInitial = m_Inertia;

    // TODO: port support for seeding specific swarm members via a BeginInitParams/EndInitParams block,
    // similar to what the pre-refactor ParticleSwarm supported. This has not yet been ported to the
    // new Algorithm-based structure (GeneticAlgorithm has the same limitation currently).

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the PSO and it's member variables
**************************************************************************************************************************************************************/
void ParticleSwarm::Destroy() {

    // Release the quad trees, if they were created
    m_pTrees.reset();

    // Release the swarm state
    m_Positions.clear();
    m_Velocities.clear();
    m_PersonalBestPositions.clear();
    m_PersonalBestObjectives.clear();

    IncDtorCount();
}

/**************************************************************************************************************************************************************
CalcSwarmMedian()

Calculates and returns the median objective function of the swarm. This value is used in the termination criteria of the PSO algorithm. The objectives are
taken by value because CalcMedian() sorts them in place.
**************************************************************************************************************************************************************/
double ParticleSwarm::CalcSwarmMedian(std::vector<double> objectives) {

    return CalcMedian(objectives.data(), static_cast<int>(objectives.size()));
}

/**************************************************************************************************************************************************************
CreateInitialSwarm()

Creates an initial set of particle positions for use in the particle swarm algorithm.
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> ParticleSwarm::CreateInitialSwarm(int swarmSize) {

    // Create the holder for the samples
    const int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<std::vector<double>> samples;

    // Generate the set of initial particle positions
    if (m_InitType == LHS_INIT) {
        // Use Latin Hypercube to initialize the space
        LatinHypercube lhs(swarmSize, numberOfParameters, numberOfParameters);

        // Extract the bounds needed to create the LHS matrix
        std::vector<double> lowerBounds(numberOfParameters);
        std::vector<double> upperBounds(numberOfParameters);
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            lowerBounds[entryParameter] = m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed();
            upperBounds[entryParameter] = m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed();
        }

        // Fill the array from the LHS object
        lhs.CreateUniformSample(lowerBounds.data(), upperBounds.data());
        samples = lhs.GetSampleMatrix();

    } else if (m_InitType == QUAD_TREE_INIT) {
        // Use quad trees to initialize the space
        // Initialize the trees if needed, one per parameter
        if (!m_pTrees) {
            m_TreeSize = numberOfParameters;
            m_pTrees = std::make_unique<QuadTree[]>(m_TreeSize);
            for (int entryTree = 0; entryTree < m_TreeSize; entryTree++) {
                // Each tree spans the bounds of its parameter
                const double lwr = m_pParamGroup->GetParamPtr(entryTree)->GetLowerBoundTransformed();
                const double upr = m_pParamGroup->GetParamPtr(entryTree)->GetUpperBoundTransformed();
                m_pTrees[entryTree].Init(lwr, upr);
            }
        }

        // Take the particles from successive combinations of the tree levels
        int lvl = 0;
        int idx = 0;
        for (int entryParticle = 0; entryParticle < swarmSize; entryParticle++) {
            // GetTreeCombo() allocates the combination with new[]; the unique_ptr releases it
            std::unique_ptr<double[]> pVals(GetTreeCombo(lvl, idx, m_pTrees.get(), m_TreeSize));

            // Expand the tree if needed
            if (!pVals) {
                for (int entryTree = 0; entryTree < m_TreeSize; entryTree++) { m_pTrees[entryTree].Expand(); }

                // Start on the first combination of the new level
                lvl++;
                idx = 0;
                pVals.reset(GetTreeCombo(lvl, idx, m_pTrees.get(), m_TreeSize));
            }
            idx++;

            // Copy the tree values into a position for the swarm
            samples.emplace_back(pVals.get(), pVals.get() + numberOfParameters);
        }

    } else if (m_InitType == RANDOM_INIT) {
        // Use random values to initialize the space
        for (int entryParticle = 0; entryParticle < swarmSize; entryParticle++) {
            // Create the vector for this particle
            std::vector<double> temp;

            // Loop and fill the vector
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                // Range of the parameter
                const double lwr = m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed();
                const double upr = m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed();
                const double range = upr - lwr;

                // Place the parameter at a uniformly random point within its range
                const double r = static_cast<double>(MyRand()) / static_cast<double>(MY_RAND_MAX);
                temp.push_back((r * range) + lwr);
            }

            // Append the vector to the sample vector
            samples.push_back(std::move(temp));
        }
    }
    else {
        // Log an error
        LogError(ERR_FILE_IO, "Unknown particle swarm initialization method");
        ExitProgram(1);
    }

    // Return to the calling function
    return samples;
}

/**************************************************************************************************************************************************************
ConstrainToBounds()

Constrains a particle's revised position to stay within its parameter bounds, taking care to preserve the angle (i.e. direction of movement) of the particle
by scaling back the velocity of every parameter of the particle by the same fraction.
**************************************************************************************************************************************************************/
void ParticleSwarm::ConstrainToBounds(int particleIndex) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<double>& position = m_Positions[particleIndex];
    std::vector<double>& velocity = m_Velocities[particleIndex];

    // Determine the most restrictive fractional move needed to keep every parameter of the particle in bounds
    double dxMin = 1.00;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        const double lwr = m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed();
        const double upr = m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed();

        const double v = velocity[entryParameter];
        const double x = position[entryParameter] - v; // original (pre-move) position

        if (position[entryParameter] > upr) {
            const double dxOld = v;
            const double dxNew = 0.5 * (upr - x);
            const double dxFrac = std::abs(dxNew / dxOld); // relative change
            if (dxFrac < dxMin) { dxMin = dxFrac; }
            m_NumUprViols++;
        }
        if (position[entryParameter] < lwr) {
            const double dxOld = v;
            const double dxNew = 0.5 * (lwr - x);
            const double dxFrac = std::abs(dxNew / dxOld); // relative change
            if (dxFrac < dxMin) { dxMin = dxFrac; }
            m_NumLwrViols++;
        }
    }

    // Apply the most restrictive fraction to every parameter of the particle
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        const double v = velocity[entryParameter];
        const double x = position[entryParameter] - v; // original (pre-move) position

        velocity[entryParameter] *= dxMin; // revised velocity
        position[entryParameter] = x + (v * dxMin); // revised position
    }
}

/**************************************************************************************************************************************************************
UpdateSwarm()

Updates the velocity and position of each particle based on it's own personal best solution (cognitive behavior) and the swarm's current best solution
(social behavior), then constrains each particle to remain within the parameter bounds.
**************************************************************************************************************************************************************/
void ParticleSwarm::UpdateSwarm(int generation) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    for (int entryParticle = 0; entryParticle < m_SwarmSize; entryParticle++) {
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            // Intermediary variables
            const double x = m_Positions[entryParticle][entryParameter];
            const double pl = m_PersonalBestPositions[entryParticle][entryParameter];
            const double pg = m_BestAlternative[entryParameter];

            // Random weights
            const double r1 = static_cast<double>(MyRand()) / static_cast<double>(MY_RAND_MAX);
            const double r2 = static_cast<double>(MyRand()) / static_cast<double>(MY_RAND_MAX);

            // Revised velocity
            double v = m_Velocities[entryParticle][entryParameter];
            v = m_Constriction * ((m_Inertia * v) + m_Cognitive * r1 * (pl - x) + m_Social * r2 * (pg - x));

            // Assign minimum perturbation to prevent stagnation. Integer parameters need a move of at least half a step to change value.
            double vmin;
            if (std::string_view(m_pParamGroup->GetParamPtr(entryParameter)->GetType()) == "real") {
                vmin = (0.01 * std::abs(x)) / (generation + 1);
            } else {
                vmin = 0.50;
            }

            if (std::abs(v) < vmin) {
                // Adjust randomized minimum velocity
                const double sgn = static_cast<double>(MyRand()) / static_cast<double>(MY_RAND_MAX); // random direction
                if (sgn >= 0.50) { v = +((1.00 + r1) * vmin); }
                else { v = -((1.00 + r2) * vmin); }
            }
            m_Velocities[entryParticle][entryParameter] = v;

            // Revised position
            m_Positions[entryParticle][entryParameter] = x + v;
        }

        // Constrain the revised position to stay within parameter limits, preserving direction of movement
        ConstrainToBounds(entryParticle);
    }

    // Reduce the inertia weight for the next generation
    if (m_bLinearInertiaReduction) {
        // Linearly reduce to zero over the course of the run
        m_Inertia = m_InertiaInitial;
        m_InertiaReductionRate = static_cast<double>(generation) / static_cast<double>(m_NumGenerationsMaximum);
    }
    m_Inertia *= (1.00 - m_InertiaReductionRate);
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of a generation with the pending state of the swarm. This is written after the positions of the generation are created and before
they are evaluated, and holds:
- The settings of the analysis and the parameters with their bounds, used to reconcile changes to the input file when warm starting.
- The swarm state: the inertia weight for the next update, the bound violation counters, the convergence value and the global best.
- Each particle's position (about to be evaluated), velocity, and personal best from the previous generation. Personal bests are omitted before the initial
  swarm has been evaluated.
The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous generation is used instead.
**************************************************************************************************************************************************************/
void ParticleSwarm::WriteCheckpointPending(int generation) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();
    const std::filesystem::path path = CheckpointPath(generation);

    // Create the file. A file already present is from an earlier, incomplete attempt at this generation of the same analysis, since a new analysis does not
    // start while checkpoint files from a previous analysis are present.
    std::ofstream file(path, std::ios::out | std::ios::trunc);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to write the particle swarm checkpoint {}", path.string()).c_str());
        return;
    }

    // Identify the file format and the generation
    file << std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    file << std::format("Generation {}\n", generation);
    file << "BeginPending\n";

    // Settings of the analysis, using the same keywords as the BeginParticleSwarm block of the input file
    file << std::format("SwarmSize {}\n", m_SwarmSize);                       // Number of particles
    file << std::format("NumGenerations {}\n", m_NumGenerationsMaximum);      // Maximum number of generations
    file << std::format("ConstrictionFactor {}\n", m_Constriction);           // Constriction factor
    file << std::format("CognitiveParam {}\n", m_Cognitive);                  // Cognitive weight
    file << std::format("SocialParam {}\n", m_Social);                        // Social weight
    file << std::format("InertiaWeight {}\n", m_InertiaInitial);              // Starting inertia weight, not the current one

    // The linear reduction recalculates its rate every generation, so only the setting is written
    if (m_bLinearInertiaReduction) {
        file << "InertiaReductionRate linear\n";
    } else {
        file << std::format("InertiaReductionRate {}\n", m_InertiaReductionRate);
    }
    file << std::format("InitPopulationMethod {}\n", PopInitTypeName(m_InitType)); // Initialization method, by name
    file << std::format("ConvergenceVal {}\n", m_StopVal);                    // Convergence value that stops the analysis

    // Gather the parameter names and their bounds, in the order used by the particle vectors
    std::string names;                                                           // Names, each preceded by a space
    std::vector<double> lowerBounds;                                             // Lower bounds, in the transformed space of the particles
    std::vector<double> upperBounds;                                             // Upper bounds, in the transformed space of the particles
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        // Add the parameter's name and bounds
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
        names += std::format(" {}", parameter->GetName());
        lowerBounds.push_back(parameter->GetLowerBoundTransformed());
        upperBounds.push_back(parameter->GetUpperBoundTransformed());
    }

    // Write the parameters and their bounds
    file << "Parameters" << names << '\n';
    file << "LowerBounds " << FormatRoundTrip(lowerBounds) << '\n';
    file << "UpperBounds " << FormatRoundTrip(upperBounds) << '\n';

    // Swarm state carried between generations
    file << std::format("Inertia {}\n", m_Inertia);
    file << std::format("UpperBoundViolations {}\n", m_NumUprViols);
    file << std::format("LowerBoundViolations {}\n", m_NumLwrViols);
    file << std::format("Convergence {}\n", m_CurStop);

    // Global best of the previous generation, which is empty before the initial swarm is evaluated (no space is written after the keyword then)
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative" << (m_BestAlternative.empty() ? "" : " ") << FormatRoundTrip(m_BestAlternative) << '\n';

    // Write each particle on its own lines, identified by its index in the swarm
    file << "BeginParticles\n";
    for (int entryParticle = 0; entryParticle < m_SwarmSize; entryParticle++) {
        file << std::format("Position {} {}\n", entryParticle, FormatRoundTrip(m_Positions[entryParticle]));
        file << std::format("Velocity {} {}\n", entryParticle, FormatRoundTrip(m_Velocities[entryParticle]));

        // Personal bests exist once the initial swarm has been evaluated. The objective is written before the position.
        if (!m_PersonalBestPositions.empty()) {
            file << std::format("PersonalBest {} {} {}\n", entryParticle, m_PersonalBestObjectives[entryParticle],
                                FormatRoundTrip(m_PersonalBestPositions[entryParticle]));
        }
    }
    file << "EndParticles\n";

    // Close the section, which marks the file as complete enough to resume from
    file << "EndPending\n";
    file.close();

    // A new generation has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the evaluated state of a generation to its checkpoint file, once the generation has been evaluated and recorded: the convergence value and the revised
global and personal bests. The positions and velocities are unchanged by the evaluation and are not repeated. The section ends with EndEvaluated; a section
without it is ignored when reading, so the generation is completed again.
**************************************************************************************************************************************************************/
void ParticleSwarm::WriteCheckpointEvaluated(int generation) {

    const std::filesystem::path path = CheckpointPath(generation);

    // Append to the file written when the generation started
    std::ofstream file(path, std::ios::out | std::ios::app);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to update the particle swarm checkpoint {}", path.string()).c_str());
        return;
    }

    // Start on a new line in case an interrupted update left a partial line at the end of the file
    file << "\nBeginEvaluated\n";

    // Results of the evaluation
    file << std::format("Convergence {}\n", m_CurStop);
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative " << FormatRoundTrip(m_BestAlternative) << '\n';

    // Revised personal best of each particle, with the objective before the position
    file << "BeginPersonalBests\n";
    for (int entryParticle = 0; entryParticle < m_SwarmSize; entryParticle++) {
        file << std::format("PersonalBest {} {} {}\n", entryParticle, m_PersonalBestObjectives[entryParticle],
                            FormatRoundTrip(m_PersonalBestPositions[entryParticle]));
    }
    file << "EndPersonalBests\n";

    // Close the section, which marks the generation as evaluated
    file << "EndEvaluated\n";
    file.close();
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final generation, once the solution loop has ended.
**************************************************************************************************************************************************************/
void ParticleSwarm::WriteCheckpointComplete(int generation) {

    // Append to the checkpoint of the final generation
    std::ofstream file(CheckpointPath(generation), std::ios::out | std::ios::app);

    // Start on a new line in case an interrupted update left a partial line, then mark the analysis as complete
    if (file) {
        file << "\nComplete\n";
        m_bCheckpointComplete = true;
    }
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of a checkpoint file, given its keyword and the values that follow it, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadIndexedVector()

Reads a particle line of the form "<keyword> <index> <values>" into the entry of the target for the particle index, growing the target if needed.
**************************************************************************************************************************************************************/
bool ReadIndexedVector(std::span<const std::string> values, std::vector<std::vector<double>>& target) {

    // The particle index comes first, followed by its values
    if (values.empty()) { return false; }
    const std::optional<int> index = ParseInt(values[0]);
    std::optional<std::vector<double>> vector = ParseDoubles(values.subspan(1));

    // The index must be valid and every value must be a number
    if (!index || *index < 0 || !vector) { return false; }

    // Store the values for the particle, growing the target to hold the index
    if (static_cast<int>(target.size()) <= *index) { target.resize(*index + 1); }
    target[*index] = std::move(*vector);
    return true;
}

/**************************************************************************************************************************************************************
ReadPersonalBest()

Reads a personal best line of the form "PersonalBest <index> <objective> <position>" into the entries for the particle index, growing the targets if needed.
**************************************************************************************************************************************************************/
bool ReadPersonalBest(std::span<const std::string> values, std::vector<std::vector<double>>& positions, std::vector<double>& objectives) {

    // The particle index and objective come first, followed by the position
    if (values.size() < 2) { return false; }
    const std::optional<int> index = ParseInt(values[0]);
    const std::optional<double> objective = ParseDouble(values[1]);
    std::optional<std::vector<double>> position = ParseDoubles(values.subspan(2));

    // The index must be valid and the objective and position must be numbers
    if (!index || *index < 0 || !objective || !position) { return false; }

    // Grow the targets together so that they stay aligned by particle
    if (static_cast<int>(positions.size()) <= *index) {
        positions.resize(*index + 1);
        objectives.resize(*index + 1, kInfinity);
    }

    // Store the personal best for the particle
    positions[*index] = std::move(*position);
    objectives[*index] = *objective;
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a settings or swarm state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, SwarmCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // The inertia reduction rate is either "linear" or a number
    if (key == "InertiaReductionRate") {
        // A linear reduction has no fixed rate
        if (!values.empty() && values[0] == "linear") {
            checkpoint.linearInertiaReduction = true;
            return true;
        }

        // Otherwise the value is the fixed rate
        const std::optional<double> rate = values.empty() ? std::nullopt : ParseDouble(values[0]);
        checkpoint.inertiaReductionRate = rate.value_or(0.0);
        return rate.has_value();
    }

    // The initialization method is written by name
    if (key == "InitPopulationMethod") {
        const std::optional<int> initType = values.empty() ? std::nullopt : PopInitTypeFromName(values[0]);
        checkpoint.initType = initType.value_or(RANDOM_INIT);
        return initType.has_value();
    }

    // Lines holding one value per parameter. The global best is empty before the initial swarm is evaluated.
    if (key == "LowerBounds" || key == "UpperBounds" || key == "BestAlternative") {
        std::optional<std::vector<double>> vector = ParseDoubles(values);
        if (!vector) { return false; }

        // Store the values in the matching field
        if (key == "LowerBounds") { checkpoint.lowerBounds = std::move(*vector); }
        else if (key == "UpperBounds") { checkpoint.upperBounds = std::move(*vector); }
        else { checkpoint.bestAlternative = std::move(*vector); }
        return true;
    }

    // All other lines hold a single number
    const std::optional<double> value = values.empty() ? std::nullopt : ParseDouble(values[0]);
    if (!value) { return false; }
    const double v = *value;

    // Settings of the analysis
    if (key == "SwarmSize") { checkpoint.swarmSize = static_cast<int>(v); }                         // Number of particles
    else if (key == "NumGenerations") { checkpoint.numGenerations = static_cast<int>(v); }          // Maximum number of generations
    else if (key == "ConstrictionFactor") { checkpoint.constriction = v; }             // Constriction factor
    else if (key == "CognitiveParam") { checkpoint.cognitive = v; }                    // Cognitive weight
    else if (key == "SocialParam") { checkpoint.social = v; }                          // Social weight
    else if (key == "InertiaWeight") { checkpoint.inertiaInitial = v; }                // Starting inertia weight
    else if (key == "ConvergenceVal") { checkpoint.stopVal = v; }                      // Convergence value

    // Swarm state
    else if (key == "Inertia") { checkpoint.inertia = v; }                             // Inertia weight for the next update
    else if (key == "UpperBoundViolations") { checkpoint.numUpperViolations = static_cast<int>(v); } // Upper bound violations so far
    else if (key == "LowerBoundViolations") { checkpoint.numLowerViolations = static_cast<int>(v); } // Lower bound violations so far
    else if (key == "Convergence") { checkpoint.curStop = v; }                         // Convergence value
    else if (key == "BestObjective") { checkpoint.bestObjective = v; }                 // Objective of the global best

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, its pending section is incomplete or malformed, or the swarm it
holds is inconsistent.

An evaluated section is only used if it is complete, so a file that was interrupted while its evaluated section was being written is read as pending. If a
generation was evaluated again after such an interruption, the last complete evaluated section is used.
**************************************************************************************************************************************************************/
std::optional<SwarmCheckpoint> ParticleSwarm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file. Particles are within the pending section, and personal bests within the evaluated section.
    enum class Section { None, Pending, Particles, Evaluated, PersonalBests };

    // Values of an evaluated section, held until the section is known to be complete
    struct EvaluatedState {
        double curStop = 1000.0;                                                 // Convergence value
        double bestObjective = kInfinity;                                         // Objective of the global best
        std::vector<double> bestAlternative;                                     // Global best position
        std::vector<std::vector<double>> personalBestPositions;                  // Personal best position of each particle
        std::vector<double> personalBestObjectives;                              // Personal best objective of each particle
        bool valid = true;                                                       // false if any line of the section was malformed
    };

    // The checkpoint being read, which remembers where it came from
    SwarmCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;               // Section the current line belongs to
    bool pendingComplete = false;                  // true once a valid pending section has been closed
    bool pendingValid = true;                      // false if any line of the pending section was malformed
    std::optional<EvaluatedState> evaluated;       // Last complete, valid evaluated section
    EvaluatedState scratch;                        // Evaluated section being read
    bool complete = false;                         // true if the completion marker follows the last evaluated section

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == kCheckpointHeader) {
            checkpoint.version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Generation number, which comes before the pending section
        } else if (key == "Generation" && section == Section::None) {
            const std::optional<int> generation = values.empty() ? std::nullopt : ParseInt(values[0]);
            if (!generation) { return std::nullopt; }
            checkpoint.generation = *generation;

        // Pending section markers. The section only counts if every line in it was valid.
        } else if (key == "BeginPending") {
            section = Section::Pending;                                          // Settings and swarm state follow
        } else if (key == "BeginParticles") {
            section = Section::Particles;                                        // Particle lines follow
        } else if (key == "EndParticles") {
            section = Section::Pending;                                          // Back to the rest of the pending section
        } else if (key == "EndPending") {
            pendingComplete = pendingValid;                                      // The section is usable if every line was valid
            section = Section::None;

        // Evaluated section markers. Each new section starts from empty, and is only kept once it is closed.
        } else if (key == "BeginEvaluated") {
            scratch = EvaluatedState{};                                          // Discard any earlier incomplete section
            section = Section::Evaluated;
        } else if (key == "BeginPersonalBests") {
            section = Section::PersonalBests;                                    // Personal best lines follow
        } else if (key == "EndPersonalBests") {
            section = Section::Evaluated;                                        // Back to the rest of the evaluated section
        } else if (key == "EndEvaluated") {
            if (scratch.valid) { evaluated = scratch; }                          // Keep the section if every line was valid
            complete = false;                                                    // A completion marker must follow this section to count
            section = Section::None;

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete") {
            complete = evaluated.has_value() && section == Section::None;

        // Values of the pending section
        } else if (section == Section::Pending) {
            pendingValid = pendingValid && ReadPendingValue(key, values, checkpoint);

        // Particles of the pending section
        } else if (section == Section::Particles) {
            // Each particle has a position, a velocity and, once evaluated, a personal best
            bool ok = false;
            if (key == "Position") { ok = ReadIndexedVector(values, checkpoint.positions); }
            else if (key == "Velocity") { ok = ReadIndexedVector(values, checkpoint.velocities); }
            else if (key == "PersonalBest") { ok = ReadPersonalBest(values, checkpoint.personalBestPositions, checkpoint.personalBestObjectives); }
            pendingValid = pendingValid && ok;

        // Values of the evaluated section
        } else if (section == Section::Evaluated) {
            if (key == "BestAlternative") {
                // The global best has one value per parameter
                std::optional<std::vector<double>> vector = ParseDoubles(values);
                scratch.valid = scratch.valid && vector.has_value();
                if (vector) { scratch.bestAlternative = std::move(*vector); }
            } else {
                // The remaining lines hold a single number
                const std::optional<double> value = values.empty() ? std::nullopt : ParseDouble(values[0]);
                scratch.valid = scratch.valid && value.has_value();
                if (key == "Convergence") { scratch.curStop = value.value_or(0.0); }
                else if (key == "BestObjective") { scratch.bestObjective = value.value_or(kInfinity); }
                else { scratch.valid = false; }
            }

        // Personal bests of the evaluated section
        } else if (section == Section::PersonalBests) {
            scratch.valid = scratch.valid && key == "PersonalBest" &&
                            ReadPersonalBest(values, scratch.personalBestPositions, scratch.personalBestObjectives);

        // Unexpected content before the pending section is complete means the file is not a usable checkpoint. Afterwards, it is left from an
        // interrupted update and is ignored.
        } else if (!pendingComplete) {
            return std::nullopt;
        }
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || !pendingComplete) { return std::nullopt; }

    // Apply the last complete evaluated section, which replaces the pending convergence value and bests
    if (evaluated) {
        checkpoint.status = complete ? SwarmCheckpointStatus::Complete : SwarmCheckpointStatus::Evaluated;

        // Results of the evaluation replace the values carried from the previous generation
        checkpoint.curStop = evaluated->curStop;
        checkpoint.bestObjective = evaluated->bestObjective;
        checkpoint.bestAlternative = std::move(evaluated->bestAlternative);
        checkpoint.personalBestPositions = std::move(evaluated->personalBestPositions);
        checkpoint.personalBestObjectives = std::move(evaluated->personalBestObjectives);
    }

    // Sizes the swarm must have
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    const std::size_t swarmSize = checkpoint.swarmSize;
    const auto sized = [numberOfParameters](const std::vector<double>& vector) { return vector.size() == numberOfParameters; };

    // Every vector must hold one value per parameter, and there must be one position and velocity per particle
    const bool vectorsConsistent =
        numberOfParameters > 0 && swarmSize > 0 &&                                                                 // A swarm and parameters exist
        checkpoint.lowerBounds.size() == numberOfParameters && checkpoint.upperBounds.size() == numberOfParameters && // Bounds of every parameter
        checkpoint.positions.size() == swarmSize && std::ranges::all_of(checkpoint.positions, sized) &&             // A position for every particle
        checkpoint.velocities.size() == swarmSize && std::ranges::all_of(checkpoint.velocities, sized) &&           // A velocity for every particle
        (checkpoint.bestAlternative.empty() || sized(checkpoint.bestAlternative));                                  // A complete global best, if any

    // Personal bests are either absent (before the initial swarm is evaluated) or present for every particle, and are required once evaluated
    const bool personalBestsConsistent =
        (checkpoint.personalBestPositions.empty() ||
         (checkpoint.personalBestPositions.size() == swarmSize && std::ranges::all_of(checkpoint.personalBestPositions, sized))) &&
        (checkpoint.status == SwarmCheckpointStatus::Pending || !checkpoint.personalBestPositions.empty());

    // Reject an inconsistent swarm
    if (!vectorsConsistent || !personalBestsConsistent) { return std::nullopt; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the checkpoint of the most recent generation. If that file is incomplete or unreadable, for example because the analysis was interrupted while it was
being written, the checkpoint of the previous generation is used instead. Returns nothing if no usable checkpoint is found.
**************************************************************************************************************************************************************/
std::optional<SwarmCheckpoint> ParticleSwarm::ReadLatestCheckpoint() {

    // Find the checkpoint files and order them from the most recent generation
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, std::ranges::greater{}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    for (const auto& [generation, path] : files) {
        std::optional<SwarmCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->generation == generation) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which generation was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }

    // No usable checkpoint was found
    return std::nullopt;
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the swarm from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- Algorithm settings (generations, weights, convergence value) take their values from the current input file. If the starting inertia weight changed, the
  inertia weight keeps the same proportion of the reduction applied so far.
- A larger swarm is filled with new particles, created with the current initialization method. A smaller swarm keeps the particles with the best personal
  bests.
- If the parameter bounds changed, positions are moved inside the new bounds. A personal best that had to be moved is no longer a solved point, so its
  objective is reset, and the global best is recalculated from the personal bests if it fell outside the new bounds.
**************************************************************************************************************************************************************/
void ParticleSwarm::RestoreCheckpoint(SwarmCheckpoint checkpoint) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Gather the current parameter names, in the order used by the particle vectors
    std::vector<std::string> names;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        names.emplace_back(m_pParamGroup->GetParamPtr(entryParameter)->GetName());
    }

    // The parameters must be the same, in the same order, for the particle vectors to have the same meaning
    if (checkpoint.parameterNames != names) {
        // Report the mismatch on the console and in the error log, then stop the analysis
        const std::string message = std::format("The parameters in {} do not match the parameters in the input file. "
                                                "Warm start requires the same parameters, in the same order, as the previous analysis.",
                                                checkpoint.file.filename().string());
        // Show the message on the console and record it in the error log (OstErrors0.txt)
        std::cout << message << std::endl;
        LogError(ERR_MISMATCH, message.c_str());
        ExitProgram(1);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Number of generations and convergence value, which decide when the analysis ends
    if (checkpoint.numGenerations != m_NumGenerationsMaximum) {
        note(std::format("NumGenerations changed from {} to {}", checkpoint.numGenerations, m_NumGenerationsMaximum));
    }
    if (checkpoint.stopVal != m_StopVal) {
        note(std::format("ConvergenceVal changed from {} to {}", checkpoint.stopVal, m_StopVal));
    }

    // Weights of the velocity update
    if (checkpoint.constriction != m_Constriction) {
        note(std::format("ConstrictionFactor changed from {} to {}", checkpoint.constriction, m_Constriction));
    }
    // Cognitive and social weights
    if (checkpoint.cognitive != m_Cognitive) {
        note(std::format("CognitiveParam changed from {} to {}", checkpoint.cognitive, m_Cognitive));
    }
    if (checkpoint.social != m_Social) {
        note(std::format("SocialParam changed from {} to {}", checkpoint.social, m_Social));
    }

    // Inertia reduction, which is either linear or a fixed rate. The rate of the linear reduction changes every generation, so it is not compared.
    if (checkpoint.linearInertiaReduction != m_bLinearInertiaReduction ||
        (!m_bLinearInertiaReduction && checkpoint.inertiaReductionRate != m_InertiaReductionRate)) {
        const auto rateName = [](bool linear, double rate) { return linear ? std::string("linear") : std::format("{}", rate); };
        note(std::format("InertiaReductionRate changed from {} to {}", rateName(checkpoint.linearInertiaReduction, checkpoint.inertiaReductionRate),
                         rateName(m_bLinearInertiaReduction, m_InertiaReductionRate)));
    }

    // Restore the inertia weight. If the starting inertia weight changed, keep the same proportion of the reduction applied so far.
    if (checkpoint.inertiaInitial == m_InertiaInitial) {
        m_Inertia = checkpoint.inertia;
    } else {
        m_Inertia = (checkpoint.inertiaInitial != 0.0) ? checkpoint.inertia * (m_InertiaInitial / checkpoint.inertiaInitial) : m_InertiaInitial;
        note(std::format("InertiaWeight changed from {} to {}", checkpoint.inertiaInitial, m_InertiaInitial));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Swarm state
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Progress of the analysis
    m_Generation = checkpoint.generation;
    m_CurStop = checkpoint.curStop;
    m_NumUprViols = checkpoint.numUpperViolations;
    m_NumLwrViols = checkpoint.numLowerViolations;

    // Global best
    m_BestObjective = checkpoint.bestObjective;
    m_BestAlternative = std::move(checkpoint.bestAlternative);

    // Particles. Personal bests are absent if the initial swarm was not yet evaluated.
    m_Positions = std::move(checkpoint.positions);
    m_Velocities = std::move(checkpoint.velocities);
    m_PersonalBestPositions = std::move(checkpoint.personalBestPositions);
    m_PersonalBestObjectives = std::move(checkpoint.personalBestObjectives);
    const bool hasPersonalBests = !m_PersonalBestPositions.empty();

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Swarm size
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const int savedSwarmSize = static_cast<int>(m_Positions.size());
    if (m_SwarmSize > savedSwarmSize) {
        // Add new particles at rest, created with the current initialization method
        for (std::vector<double>& position : CreateInitialSwarm(m_SwarmSize - savedSwarmSize)) {
            m_Velocities.emplace_back(numberOfParameters, 0.00);

            // Until a new particle is evaluated, its personal best is its starting position with no objective
            if (hasPersonalBests) {
                m_PersonalBestPositions.push_back(position);
                m_PersonalBestObjectives.push_back(kInfinity);
            }

            // Add the particle's position last, since it is moved
            m_Positions.push_back(std::move(position));
        }

        // Report the added particles
        note(std::format("SwarmSize changed from {} to {}; {} particles were added", savedSwarmSize, m_SwarmSize, m_SwarmSize - savedSwarmSize));

    } else if (m_SwarmSize < savedSwarmSize) {
        // Rank the particles by personal best. Before the initial swarm is evaluated there is no ranking, so the first particles are kept.
        std::vector<int> keep(savedSwarmSize);
        std::iota(keep.begin(), keep.end(), 0);
        if (hasPersonalBests) {
            std::ranges::stable_sort(keep, std::ranges::less{}, [this](int index) { return m_PersonalBestObjectives[index]; });
        }

        // Keep the best ranked particles, in their original order
        keep.resize(m_SwarmSize);
        std::ranges::sort(keep);

        // Reduces a per-particle vector to the kept particles
        const auto select = [&keep](auto& values) {
            std::remove_reference_t<decltype(values)> kept;
            for (const int index : keep) { kept.push_back(std::move(values[index])); }
            values = std::move(kept);
        };

        // Apply the selection to every per-particle vector
        select(m_Positions);
        select(m_Velocities);

        // Personal bests only exist once the initial swarm has been evaluated
        if (hasPersonalBests) {
            select(m_PersonalBestPositions);
            select(m_PersonalBestObjectives);
        }

        // Report the removed particles
        note(std::format("SwarmSize changed from {} to {}; {} particles were removed", savedSwarmSize, m_SwarmSize, savedSwarmSize - m_SwarmSize));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Compare the current bounds with the bounds of the previous analysis
    std::vector<double> lowerBounds(numberOfParameters);                         // Current lower bounds (transformed)
    std::vector<double> upperBounds(numberOfParameters);                         // Current upper bounds (transformed)
    bool boundsChanged = false;                                                  // true if any parameter's bounds changed
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        // Get the current bounds of the parameter
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
        lowerBounds[entryParameter] = parameter->GetLowerBoundTransformed();
        upperBounds[entryParameter] = parameter->GetUpperBoundTransformed();

        // Report each parameter whose bounds changed
        if (lowerBounds[entryParameter] != checkpoint.lowerBounds[entryParameter] ||
            upperBounds[entryParameter] != checkpoint.upperBounds[entryParameter]) {
            // Remember that the swarm must be moved inside the new bounds, and report the change
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", names[entryParameter],
                             checkpoint.lowerBounds[entryParameter], checkpoint.upperBounds[entryParameter],
                             lowerBounds[entryParameter], upperBounds[entryParameter]));
        }
    }

    if (boundsChanged) {
        // Moves a vector inside the current bounds and reports if any value was moved
        const auto clampToBounds = [&](std::vector<double>& values) {
            bool moved = false;
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                // Clamp the value and note if it had to move
                const double clamped = std::clamp(values[entryParameter], lowerBounds[entryParameter], upperBounds[entryParameter]);
                moved = moved || (clamped != values[entryParameter]);
                values[entryParameter] = clamped;
            }
            return moved;
        };

        // Move every position inside the bounds. Velocities are kept, and are limited by the next swarm update.
        for (std::vector<double>& position : m_Positions) {
            clampToBounds(position);
        }

        // A personal best that had to be moved was never solved at its new position, so its objective is reset
        for (std::size_t entryParticle = 0; entryParticle < m_PersonalBestPositions.size(); entryParticle++) {
            if (clampToBounds(m_PersonalBestPositions[entryParticle])) {
                m_PersonalBestObjectives[entryParticle] = kInfinity;
            }
        }

        // Check the global best against the bounds, using a copy so that the original is only replaced if it is outside them
        if (std::vector<double> best = m_BestAlternative; !best.empty() && clampToBounds(best)) {
            m_BestAlternative.clear();
            m_BestObjective = kInfinity;

            // Use the best remaining personal best, if any personal best still has an objective
            if (hasPersonalBests) {
                GetBestSingleObjective(m_PersonalBestObjectives, m_BestObjectiveIteration, m_BestObjectiveIndexIteration);

                // An infinite objective means every personal best was reset, so the global best stays empty until the next evaluation
                if (std::isfinite(m_BestObjectiveIteration)) {
                    m_BestObjective = m_BestObjectiveIteration;
                    m_BestAlternative = m_PersonalBestPositions[m_BestObjectiveIndexIteration];
                }
            }
            note("The previous best solution is outside the new bounds and was replaced");
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the analysis resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedGeneration = checkpoint.generation;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == SwarmCheckpointStatus::Complete);
}

/**************************************************************************************************************************************************************
RestoreCompletedAnalysis()

Used by the PSO-Levenberg-Marquardt hybrid to decide if the particle swarm phase can be skipped. If warm starting and the most recent checkpoint marks a
particle swarm analysis that is finished under the current settings, loads its best solution and returns true. Returns false otherwise, including when the
number of generations was raised, or the convergence value lowered, so that the analysis would continue; the particle swarm phase then resumes as usual.
**************************************************************************************************************************************************************/
bool ParticleSwarm::RestoreCompletedAnalysis() {

    // Only a warm start can skip the particle swarm phase
    if (!m_bWarmStart) { return false; }

    // The most recent checkpoint must mark a completed analysis with a best solution
    const std::optional<SwarmCheckpoint> checkpoint = ReadLatestCheckpoint();
    if (!checkpoint || checkpoint->status != SwarmCheckpointStatus::Complete || checkpoint->bestAlternative.empty()) { return false; }

    // The analysis must also be finished under the current settings, using the same test as the solution loop in Optimize()
    if (m_NumGenerationsMaximum > checkpoint->generation && checkpoint->curStop >= m_StopVal) { return false; }

    // The parameters must match the current setup. If they do not, the particle swarm phase reports the mismatch when it resumes.
    const int numberOfParameters = m_pParamGroup->GetNumParams();
    if (static_cast<int>(checkpoint->parameterNames.size()) != numberOfParameters) { return false; }
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        if (checkpoint->parameterNames[entryParameter] != m_pParamGroup->GetParamPtr(entryParameter)->GetName()) { return false; }
    }

    // Load the result of the completed analysis
    m_Generation = checkpoint->generation;
    m_CurStop = checkpoint->curStop;
    m_BestObjective = checkpoint->bestObjective;
    m_BestAlternative = checkpoint->bestAlternative;
    return true;
}

/**************************************************************************************************************************************************************
EvaluateGeneration()

Evaluates the current swarm positions, revises the personal and global bests, updates the convergence value, and records the result as the given generation.
The record is skipped if writeRecord is false, which is used when a resumed generation was already recorded before the analysis was interrupted.
**************************************************************************************************************************************************************/
void ParticleSwarm::EvaluateGeneration(int generation, bool writeRecord) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Evaluate every particle. Solves found in the cache are not repeated if caching is enabled.
    std::vector<double> objectives(m_SwarmSize, kInfinity);
    ManageSingleObjectiveIterations(m_Positions, 0, numberOfParameters, objectives);

    // Revise the personal bests. Before the initial swarm is evaluated there are no personal bests, so they start out equal to the evaluated positions.
    if (m_PersonalBestPositions.empty()) {
        m_PersonalBestPositions = m_Positions;
        m_PersonalBestObjectives = objectives;
    } else {
        // Keep the new position of each particle that improved on its personal best
        for (int entryParticle = 0; entryParticle < m_SwarmSize; entryParticle++) {
            if (objectives[entryParticle] < m_PersonalBestObjectives[entryParticle]) {
                m_PersonalBestPositions[entryParticle] = m_Positions[entryParticle];
                m_PersonalBestObjectives[entryParticle] = objectives[entryParticle];
            }
        }
    }

    // Revise the global best from the personal bests, if there is an improvement
    GetBestSingleObjective(m_PersonalBestObjectives, m_BestObjectiveIteration, m_BestObjectiveIndexIteration);
    if (m_BestAlternative.empty() || m_BestObjectiveIteration < m_BestObjective) {
        m_BestObjective = m_BestObjectiveIteration;
        m_BestAlternative = m_PersonalBestPositions[m_BestObjectiveIndexIteration];
    }

    // Compare the best objective with the median of the generation to measure convergence
    m_CurStop = CalculateConvergence(CalcSwarmMedian(objectives));

    // Set the best values into the parameter group, which is used when the generation is recorded
    for (int entryParam = 0; entryParam < numberOfParameters; entryParam++) {
        m_pParamGroup->GetParamPtr(entryParam)->SetEstimatedValueTransformed(m_BestAlternative[entryParam]);
    }

    // Record the generation in the output file, unless it is already recorded
    m_Generation = generation;
    if (writeRecord) {
        WriteRecord2(m_Generation, m_BestObjective, m_CurStop, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using PSO.

The swarm is checkpointed every generation. When warm starting, the swarm is restored from the most recent checkpoint, the previous model solves are loaded
into the cache, and a generation that was interrupted before it was fully evaluated is completed before the solution loop resumes. The cache is only checked
if caching is enabled in the input file; otherwise the interrupted generation is solved again in full.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void ParticleSwarm::Optimize() {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    if (m_bWarmStart) {
        // Find the most recent checkpoint of the previous analysis. Warm start cannot continue without one.
        std::optional<SwarmCheckpoint> checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            // Report the missing checkpoint on the console and in the error log, then stop the analysis
            const std::string message = std::format("Warm start requested, but no particle swarm checkpoint ({}<generation>{}) was found in {}. "
                                                    "Warm start requires a previous analysis run with checkpointing.",
                                                    kCheckpointStem, kCheckpointExtension, std::filesystem::current_path().string());
            // Show the message on the console and record it in the error log (OstErrors0.txt)
            std::cout << message << std::endl;
            LogError(ERR_FILE_IO, message.c_str());
            ExitProgram(1);
        }

        // Restore the swarm, reconciling any changes to the input file
        std::cout << std::format("Warm start: resuming from {}", checkpoint->file.filename().string()) << std::endl;
        RestoreCheckpoint(*checkpoint);

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (!ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty()) {
        // A new analysis would overwrite the checkpoints of a previous analysis, and any it did not overwrite could later be mistaken for this one.
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide.
        const std::string message = std::format("Checkpoint files from a previous particle swarm analysis ({}<generation>{}) were found in {}. "
                                                "To resume that analysis, set OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                                kCheckpointStem, kCheckpointExtension, std::filesystem::current_path().string());

        // Show the message on the console and record it in the error log (OstErrors0.txt), then stop the analysis
        std::cout << message << std::endl;
        LogError(ERR_FILE_IO, message.c_str());
        ExitProgram(1);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    if (!m_bWarmStart) {
        // Start a clean analysis
        // Write the information to the primary log file
        WriteSetup2("ParticleSwarm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams());
        WriteStartingMetrics();

        // Generate the remaining swarm positions
        m_Positions = CreateInitialSwarm(m_SwarmSize - 1);

        // Initialize the current parameter values as the first particle
        std::vector<double> initialConditions;
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            initialConditions.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetInitialValueTransformed());
        }
        m_Positions.insert(m_Positions.begin(), initialConditions);

        // Initial velocities are zero, and there are no personal bests until the initial swarm is evaluated
        m_Velocities = std::vector<std::vector<double>>(m_SwarmSize, std::vector<double>(numberOfParameters, 0.00));
        m_PersonalBestPositions.clear();
        m_PersonalBestObjectives.clear();

        // Checkpoint, evaluate and record the initial swarm as generation 0
        WriteCheckpointPending(0);
        EvaluateGeneration(0, true);
        WriteCheckpointEvaluated(0);

    } else if (m_ResumedStatus == SwarmCheckpointStatus::Pending) {
        // Complete the generation that was interrupted. Positions solved before the interruption are found in the cache if caching is enabled.
        const int solvesBefore = m_NumSolves;
        EvaluateGeneration(m_ResumedGeneration, !IsIterationRecorded(m_ResumedGeneration));

        // Count the solves needed to complete the generation, for the ending metrics, then mark the generation as evaluated
        m_ResumedSolves = m_NumSolves - solvesBefore;
        WriteCheckpointEvaluated(m_ResumedGeneration);
    }

    // Enter the solution loop. A resumed analysis that was evaluated or complete continues directly from here.
    while (m_NumGenerationsMaximum > m_Generation && m_CurStop >= m_StopVal) {

        // Update the velocity and position of every particle
        UpdateSwarm(m_Generation);

        // Checkpoint the new positions, then evaluate and record them as the next generation
        WriteCheckpointPending(m_Generation + 1);
        EvaluateGeneration(m_Generation + 1, true);
        WriteCheckpointEvaluated(m_Generation);
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further generations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete(m_Generation);
    }

    // Restore the initial inertia weight
    m_Inertia = m_InertiaInitial;

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();

}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the swarm.
**************************************************************************************************************************************************************/
void ParticleSwarm::WriteStartingMetrics() {

    // Open the log file. A FILE* is used because the parameter group writes its column names through one.
    std::FILE* pFile = std::fopen(kOutputFile.data(), "a");
    if (pFile == nullptr) { return; }

    // Log the algorithm setup information
    std::string text = std::format("Swarm Size              : {}\n", m_SwarmSize);
    text += std::format("Constriction Factor     : {:.2f}\n", m_Constriction);
    text += std::format("Cognitive Weight        : {:.2f}\n", m_Cognitive);
    text += std::format("Social Weight           : {:.2f}\n", m_Social);
    text += std::format("Inertia Weight          : {:.2f}\n", m_Inertia);

    // Name of the initialization method
    text += "Initialization Method   : ";
    if (m_InitType == RANDOM_INIT) { text += "Random\n"; }
    else if (m_InitType == QUAD_TREE_INIT) { text += "Quad-Tree\n"; }
    else if (m_InitType == LHS_INIT) { text += "Latin Hypercube Sampling\n"; }
    else { text += "Unknown\n\n"; }

    // Write the column headings of the results table, with the parameter names written by the parameter group
    text += std::format("Run   {:<12}  ", "Objective"); // TODO: align columns
    std::fputs(text.c_str(), pFile);
    m_pParamGroup->Write(pFile, WRITE_BNR);
    std::fputs("Convergence\n", pFile);

    // Close the log file
    std::fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void ParticleSwarm::WriteEndingMetrics() {

    // Open the log file. A FILE* is used because the optimal solution is written through one.
    std::FILE* pFile = std::fopen(kOutputFile.data(), "a");
    if (pFile == nullptr) { return; }

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    std::string metrics = "\nAlgorithm Metrics\n";
    metrics += "Algorithm               : Particle Swarm Optimization\n";
    metrics += std::format("Desired Convergence Val : {:E}\n", m_StopVal);
    metrics += std::format("Actual Convergence Val  : {:E}\n", m_CurStop);

    // Progress of the analysis and bound violations
    metrics += std::format("Max Generations         : {}\n", m_NumGenerationsMaximum);
    metrics += std::format("Actual Generations      : {}\n", m_Generation);
    metrics += std::format("Upper Bound Violations  : {}\n", m_NumUprViols);
    metrics += std::format("Lower Bound Violations  : {}\n", m_NumLwrViols);
    std::fputs(metrics.c_str(), pFile);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Names of the checkpoint states, as reported to the user
        constexpr auto statusName = [](SwarmCheckpointStatus status) {
            switch (status) {
                case SwarmCheckpointStatus::Pending: return "pending";
                case SwarmCheckpointStatus::Evaluated: return "evaluated";
                default: return "complete";
            }
        };

        // Generation the analysis resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed from generation {} ({})\n", m_ResumedGeneration, statusName(m_ResumedStatus));

        // Model solves needed to complete an interrupted generation. Fewer than the swarm size means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of {} alternatives solved to complete generation {}\n",
                                m_ResumedSolves, m_SwarmSize, m_ResumedGeneration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& note : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", note);
        }

        // Write the warm start description with the other algorithm metrics
        std::fputs(text.c_str(), pFile);
    }

    // Report if the analysis converged
    if (m_CurStop <= m_StopVal) {
        std::fputs("Algorithm successfully converged on a solution\n", pFile);
    }
    else {
        std::fputs("Algorithm failed to converge on a solution, more generations may be needed\n", pFile);
    }

    // Close the log file
    std::fclose(pFile);
}


/**************************************************************************************************************************************************************
Calibrate()

Solve the Least-Squares minimization problem using PSO.
**************************************************************************************************************************************************************/
/*void ParticleSwarm::Calibrate(void) {
   int id;
   char fileName[DEF_STR_SZ];
   FILE * pFile;

   NEW_PRINT("StatsClass", 1);
   m_pStats = new StatsClass(m_pModel);
   MEM_CHECK(m_pStats);
   RegisterStatsPtr(m_pStats);

   Optimize();

   MPI_Comm_rank(MPI_COMM_WORLD, &id);

   //compute statistics (variance and covariance)
   m_pStats->CalcStats();

   if(id == 0) {
      sprintf(fileName, "OstOutput%d.txt", id);

      //write statistics of best parameter set to output file
      pFile = fopen(fileName, "a");
      m_pStats->WriteStats(pFile);
      fclose(pFile);

      //write statistics of best parameter set to output file
      m_pStats->WriteStats(stdout);
   }
}*/

/**************************************************************************************************************************************************************
PSO_Program()

Calibrate the model using PSO.
**************************************************************************************************************************************************************/
void PSO_Program([[maybe_unused]] int argC, [[maybe_unused]] StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the particle swarm algorithm
       ParticleSwarm *PSO = new ParticleSwarm();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       PSO->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
}


namespace {

/**************************************************************************************************************************************************************
PreservePhaseFile()

Renames an output file written during the PSO phase of the hybrid algorithm so that it is not overwritten by the Levenberg-Marquardt phase. An existing file
with the target name is replaced.
**************************************************************************************************************************************************************/
void PreservePhaseFile(std::string_view fileStem, int rank) {

    // Names of the file written by the PSO phase and of its preserved copy
    const std::filesystem::path sourceName = std::format("{}{}.txt", fileStem, rank);
    const std::filesystem::path targetName = std::format("{}PSO{}.txt", fileStem, rank);

    // Replace any existing preserved copy. The error_code overloads report failures without throwing, and failures are ignored as before.
    std::error_code error;
    std::filesystem::remove(targetName, error);
    std::filesystem::rename(sourceName, targetName, error);
}

} // namespace

/**************************************************************************************************************************************************************
PSO_LEVMAR_Program()

Calibrate the model using the PSO-Levenberg-Marquardt hybrid. The PSO algorithm is used to locate the region of the best solution, which is then used as the
starting point of the Levenberg-Marquardt algorithm.

When warm starting, the PSO phase resumes from its most recent checkpoint. If the PSO phase had already finished, it is skipped, and the Levenberg-Marquardt
phase resumes from its own checkpoints, or starts from the best PSO solution if it had not started. A Levenberg-Marquardt phase that follows a PSO phase run
(or resumed) in this analysis always starts from the beginning.

Checkpoints of the Levenberg-Marquardt phase are checked before the PSO phase runs, so that a problem with them is reported before the PSO phase is solved:
- Without warm start, checkpoints of either phase from a previous analysis stop the analysis with an error.
- With warm start, Levenberg-Marquardt checkpoints stop the analysis with an error if the PSO phase is not finished, since the PSO phase would be continued
  and the Levenberg-Marquardt phase would then start again from its new best solution.
**************************************************************************************************************************************************************/
void PSO_LEVMAR_Program([[maybe_unused]] int argC, [[maybe_unused]] StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the particle swarm algorithm.
       ParticleSwarm *PSO = new ParticleSwarm();

       // A new analysis must not find checkpoints of the Levenberg-Marquardt phase from a previous analysis. Checking here, rather than when that phase
       // starts, reports the problem before the PSO phase is solved. ExitProgram() aborts every MPI process, so the secondary workers do not wait.
       const bool lmCheckpointsExist = LevenbergAlgorithm::CheckpointsExist();
       if (!PSO->m_bWarmStart && lmCheckpointsExist) {
           const std::string message = std::format("Checkpoint files from a previous Levenberg-Marquardt analysis ({}) were found in {}. To resume that "
                                                   "analysis, set OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                                   LevenbergAlgorithm::CheckpointFilePattern(), std::filesystem::current_path().string());
           std::cout << message << std::endl;
           LogError(ERR_FILE_IO, message.c_str());
           ExitProgram(1);
       }

       // When warm starting after the particle swarm phase finished, skip that phase and start the Levenberg-Marquardt phase from its best solution.
       // Every rank must know, since the secondary workers otherwise wait to serve the particle swarm phase.
       const bool psoComplete = PSO->RestoreCompletedAnalysis();

       // Levenberg-Marquardt checkpoints can only be resumed after a finished PSO phase. Otherwise the PSO phase continues, and the Levenberg-Marquardt
       // phase would then start again, which the checkpoints would prevent. This is checked before the decision is shared, as above.
       if (PSO->m_bWarmStart && !psoComplete && lmCheckpointsExist) {
           const std::string message = std::format("Checkpoint files from a previous Levenberg-Marquardt phase ({}) were found in {}, but the particle swarm "
                                                   "phase is not finished under the current settings and will be continued, so the Levenberg-Marquardt phase "
                                                   "must start again. Move or delete these files to continue the analysis.",
                                                   LevenbergAlgorithm::CheckpointFilePattern(), std::filesystem::current_path().string());
           std::cout << message << std::endl;
           LogError(ERR_FILE_IO, message.c_str());
           ExitProgram(1);
       }

       PSO->BroadcastToWorkers(psoComplete);

       if (psoComplete) {
           // The best PSO solution was loaded by RestoreCompletedAnalysis(). The PSO output files were already preserved when the phase finished.
           if (lmCheckpointsExist) {
               std::cout << "Warm start: the particle swarm phase is complete. Resuming the Levenberg-Marquardt phase from its checkpoints." << std::endl;
           } else {
               std::cout << "Warm start: the particle swarm phase is complete. Starting the Levenberg-Marquardt phase from its best solution." << std::endl;
           }

       } else {
           // Solve the first phase. When warm starting, this resumes from the most recent PSO checkpoint.
           PSO->Optimize();

           // Each secondary worker signals that it is ready for work before being told to terminate, and that final ready signal is not received by
           // TerminateWorkers(). Clear it here so that it is not mistaken for a ready worker during the Levenberg-Marquardt phase.
           PSO->ReceiveFinalReadySignals();

           // Preserve the PSO output before it is overwritten by the Levenberg-Marquardt phase
           PreservePhaseFile("OstOutput", rank);
           PreservePhaseFile("OstModel", rank);

           // Preserve the PSO model archive. The worker solve counters restart in the Levenberg-Marquardt phase, so its archived runs would otherwise
           // collide with the PSO runs. All workers have finished archiving once their final ready signal has been received above.
           if (std::filesystem::exists("archive")) {
               std::filesystem::remove_all("archivePSO");
               std::filesystem::rename("archive", "archivePSO");
           }
       }

       // Create the Levenberg-Marquardt algorithm
       LevenbergAlgorithm *LM = new LevenbergAlgorithm();

       // The warm start setting applies to both phases. The Levenberg-Marquardt phase resumes only if the PSO phase was already finished and the
       // Levenberg-Marquardt phase had started (checked above). Otherwise it starts from the beginning, so turn warm start off and tell the user.
       if (LM->m_bWarmStart && !(psoComplete && lmCheckpointsExist)) {
           std::cout << "Warm start: the Levenberg-Marquardt phase starts from the beginning" << std::endl;
           LM->m_bWarmStart = false;
       }

       // Start the Levenberg-Marquardt phase from the best PSO solution. When the phase resumes, its checkpoints replace this starting point.
       ParameterGroup* pParamGroup = LM->GetParamGroupPtr();
       for (int entryParam = 0; entryParam < pParamGroup->GetNumParams(); entryParam++) {
           pParamGroup->GetParamPtr(entryParam)->SetEstimatedValueTransformed(PSO->m_BestAlternative[entryParam]);
       }

       // Solve the second phase. This reconfigures the secondary workers that were terminated at the end of the PSO phase
       LM->Optimize();

   } else {
       // This is a secondary worker. Learn if the particle swarm phase is skipped by a warm start, from the decision the primary worker shares above.
       const bool psoComplete = ModelWorker::ReceiveBroadcastFromPrimary();

       // Serve the PSO phase only if the primary worker is running it
       if (!psoComplete) {
           // Serve the PSO phase until terminated by the primary worker
           ModelWorker workerPSO = ModelWorker(true);
           workerPSO.WorkMPI();

           // Preserve the PSO output before it is overwritten by the Levenberg-Marquardt phase
           PreservePhaseFile("OstModel", rank);
       }

       // Reconfigure from the primary worker and serve the Levenberg-Marquardt phase
       ModelWorker workerLM = ModelWorker(true);
       workerLM.WorkMPI();
   }
}
