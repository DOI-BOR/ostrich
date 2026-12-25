/******************************************************************************
The Levenberg-Marquardt algorithm is a hybrid numerical optimization method 
that initially uses the Steepest-Descent technique. However, since it is 
known that the Steepest-Descent algorithm converges very slowly near the 
optimum point, it is desirable to smoothly transition to a polynomial 
approximation method near the optimum. This implementation of the Levenberg 
algorithm is based upon the description/solution provided in the WinPEST 
user's manual, pages 9-42.

******************************************************************************/

// Include the class header
#include "LevenbergAlgorithm.h"

// Include custom classes
#include "ReadUtility.h"                                                         // ConfigFile, for reading the BeginLevMarAlg block of the input file

// Include C++ classes
#include <algorithm>                                                             // std::ranges::sort, std::clamp
#include <cmath>                                                                 // std::isfinite
#include <cstdio>                                                                // std::FILE, for the shared output writers
#include <format>                                                                // std::format, for writing checkpoints and messages
#include <fstream>                                                               // std::ifstream and std::ofstream, for checkpoint files
#include <span>                                                                  // std::span, for the values on a checkpoint line
#include <string_view>                                                           // std::string_view, for the checkpoint constants
#include <utility>                                                               // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants and helpers

The analysis is checkpointed to one file per iteration, OstGmlIteration_<i>.txt. Values are written in their shortest round-trip form so that a restored
analysis is identical to the analysis that was checkpointed. The shared reading, writing and file handling functions are in ReadUtility, WriteUtility2,
Utility and MathClass.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();          // Objective of an alternative that has not been solved
constexpr int kCheckpointVersion = 1;                                             // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstGmlIteration_";                  // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";                        // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichGmlCheckpoint";           // First keyword of every checkpoint file
constexpr std::string_view kOutputFile = "OstOutput0.txt";                       // Output file of the primary worker

// Path of the checkpoint file of an iteration
std::filesystem::path CheckpointPath(int iteration) {
    return NumberedFilePath(kCheckpointStem, iteration, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
ReduceCentralSamples()

For central differences, keeps only the upper sample of each parameter (every second sample) and its objective. The upper samples are then used with the
objectives in the lambda search, in the same way as the single samples of forward and backward differences.
**************************************************************************************************************************************************************/
void ReduceCentralSamples(std::vector<std::vector<double>>& samples, std::vector<double>& objectives) {
    // Keep the upper location as the gradient location
    std::vector<double> objectivesReduced;
    std::vector<std::vector<double>> samplesReduced;

    for (std::size_t entry = 1; entry < samples.size(); entry += 2) {
        objectivesReduced.push_back(objectives[entry]);
        samplesReduced.push_back(samples[entry]);
    }

    objectives = std::move(objectivesReduced);
    samples = std::move(samplesReduced);
}

/**************************************************************************************************************************************************************
ReadSingle()

Reads the single value of a checkpoint line. Returns nothing if there is not exactly one value or it is not a number.
**************************************************************************************************************************************************************/
std::optional<double> ReadSingle(std::span<const std::string> values) {
    return values.size() == 1 ? ParseDouble(values[0]) : std::nullopt;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a settings or state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, GmlCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return !values.empty();
    }

    // The derivative type is written by name
    if (key == "DerivativeType") {
        const std::optional<int> type = values.size() == 1 ? DerivativeTypeFromName(values[0]) : std::nullopt;
        checkpoint.derivativeType = type.value_or(FIRST_FORWARD);
        return type.has_value();
    }

    // The base point flag is yes or no
    if (key == "IncludesBasePoint") {
        checkpoint.includesBasePoint = values.size() == 1 && values[0] == "yes";
        return values.size() == 1 && (values[0] == "yes" || values[0] == "no");
    }

    // Lines holding one value per parameter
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
    const std::optional<double> value = ReadSingle(values);
    if (!value) { return false; }
    const double v = *value;

    // Settings of the analysis
    if (key == "MaximumIterations") { checkpoint.maximumIterations = static_cast<int>(v); }
    else if (key == "ConvergenceTolerance") { checkpoint.convergenceTolerance = v; }
    else if (key == "InitialStepSize") { checkpoint.initialStepSize = v; }
    else if (key == "StepScale") { checkpoint.stepScale = v; }
    else if (key == "StepTolerance") { checkpoint.stepTolerance = v; }
    else if (key == "MinimumLambdas") { checkpoint.minimumLambdas = static_cast<int>(v); }
    else if (key == "NumberOfProcesses") { checkpoint.numberOfProcesses = static_cast<int>(v); }

    // State carried into the iteration
    else if (key == "StepSize") { checkpoint.stepSize = v; }
    else if (key == "ObjectiveTolerance") { checkpoint.objectiveTolerance = v; }
    else if (key == "BestObjective") { checkpoint.bestObjective = v; }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(GmlCheckpointStatus status) {
    switch (status) {
        case GmlCheckpointStatus::Pending: return "pending";
        case GmlCheckpointStatus::Jacobian: return "jacobian";
        case GmlCheckpointStatus::Evaluated: return "evaluated";
        default: return "complete";
    }
}

} // namespace

/******************************************************************************
CTOR()

Initialize data members to reasonable defaults. Certain defaults are then
overridden by the settings of the BeginLevMarAlg block of the input file.
******************************************************************************/
LevenbergAlgorithm::LevenbergAlgorithm() {

    // Read the input file into memory
    ConfigFile config(GetInFileName(), "LevenbergAlgorithm::CTOR");

    // Check that the BeginLevMarAlg block is closed, then return to its start. The block is required, so a missing block stops the program.
    config.Find("EndLevMarAlg");
    config.Rewind();
    config.Find("BeginLevMarAlg");

    // Read each line of the block. A setting that cannot be read keeps its default value.
    for (std::string line = config.Next(); !Contains(line, "EndLevMarAlg"); line = config.Next()) {

        if (Contains(line, "ConvergenceTolerance")) {
            // Set the convergence tolerance
            ReadFieldValue(line, 1, m_ObjectiveToleranceMaximum);
        }
        else if (Contains(line, "StepSize")) {
            // Set the initial step size
            ReadFieldValue(line, 1, m_StepSize);
        }
        else if (Contains(line, "StepScale")) {
            // Set the step size adjustment factor
            ReadFieldValue(line, 1, m_StepSizeScaleFactor);
        }
        else if (Contains(line, "MaximumIterations")) {
            // Set the maximum number of iterations
            ReadFieldValue(line, 1, m_NumIterationMaximum);
        }
        else if (Contains(line, "StepTolerance")) {
            // Set the step size tolerance
            ReadFieldValue(line, 1, m_StepToleranceMaximum);
        }
        else if (Contains(line, "MinimumLambdas")) {
            // Set the minimum number of lambdas tried in the lambda search
            ReadFieldValue(line, 1, m_LambdasMinimum);
        }
        else if (Contains(line, "DerivativeType")) {
            // Set the derivative type. An unknown name keeps the default type.
            if (const std::optional<int> derivativeType = DerivativeTypeFromName(Field(line, 1))) { m_DerivativeType = *derivativeType; }
        }
        else {
            // Report a keyword that is not part of the block
            LogError(ERR_FILE_IO, std::format("Unknown token: {}", line).c_str());
        }
    }

    // Keep the step size of the input file. The step size is reduced as the analysis progresses, and a warm start compares the input file with the
    // checkpoint.
    m_InitialStepSize = m_StepSize;

    IncCtorCount();
}/* end CTOR */

/******************************************************************************
Destroy()

Frees up the various matrices and vectors used by the algorithm.
******************************************************************************/
void LevenbergAlgorithm::Destroy(void) {

    IncDtorCount();
}/* end Destroy() */



/******************************************************************************
Optimize()

Perform calibration using either Levenberg-Marquardt or GML-MS.

The analysis is checkpointed every iteration. When warm starting, the checkpoints of every iteration are read, the Jacobian of each finished iteration is
rebuilt, the previous model solves are loaded into the cache, and the analysis resumes from the most recent checkpoint. The cache is only checked if caching
is enabled in the input file; otherwise model solves of an interrupted iteration are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
******************************************************************************/
void LevenbergAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::vector<GmlCheckpoint> checkpoints;

    if (m_bWarmStart) {
        // Read the checkpoints of the previous analysis. The analysis stops if they cannot be used.
        checkpoints = ReadCheckpoints();

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();
        m_SolvesAtResume = m_NumSolves;

    } else if (CheckpointsExist()) {
        // A new analysis would overwrite the checkpoints of a previous analysis, and any it did not overwrite could later be mistaken for this one.
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide.
        StopWithError(std::format("Checkpoint files from a previous Levenberg-Marquardt analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Current bounds of the parameters (transformed), used by both starts and by the solution loop
    std::vector<double> lowerValues;
    std::vector<double> upperValues;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        lowerValues.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        upperValues.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }

    // Working values of the solution loop, from a new analysis or restored from the checkpoints
    LoopState state = m_bWarmStart ? RestoreCheckpoints(checkpoints, lowerValues, upperValues) : StartAnalysis(lowerValues, upperValues);

    // Enter the solution loop
    while (state.continueIterations) {

        // Solve for the Jacobian
        if (state.jacobianSolve) {
            // Initialize the objectives for the solve
            state.objectivesJacobian = std::vector<double>(state.samples.size(), INFINITY);

            // Solve the samples
            ManageSingleObjectiveIterations(state.samples, 0, m_pParamGroup->GetNumParams(), state.objectivesJacobian);

            // Set the base point as the best. This is the initial condition in iteration zero, or a best solution moved by a warm start.
            if (state.includesBasePoint) {
                m_BestObjective = state.objectivesJacobian.back();

                state.objectivesJacobian.pop_back();
                state.samples.pop_back();
                state.includesBasePoint = false;
            }

            // Evaluate for the Jacobian matrix
            CalculateJacobian2(m_BestAlternative, m_BestObjective, state.objectivesJacobian, state.samples, m_DerivativeType, state.lockedParameters,
                               state.jacobian);

            // Write the gradient information to the checkpoint file
            WriteCheckpointJacobian(state.samples, state.objectivesJacobian, state.lockedParameters, state.jacobian.back());

            // Handle any adjustements needed to the jacobian samples
            if (m_DerivativeType == FIRST_CENTRAL) {
                ReduceCentralSamples(state.samples, state.objectivesJacobian);
            }

            // Toggle the jacobian solve to indicate lambda compute
            state.jacobianSolve = false;

        }

        // Keep the best output from the gradient for later comparison
        double bestObjectiveGradient;
        int bestObjectiveIndexGradient;

        GetBestSingleObjective(state.objectivesJacobian, bestObjectiveGradient, bestObjectiveIndexGradient);
        std::vector<double> bestAlternativeGradient = state.samples[bestObjectiveIndexGradient];


        // Go into a line search for the solution while lambdas produce improvement
        int lambdaCounter = 0;
        double bestLambda;
        int lambdaDirection;
        std::vector<double> objectivesLambda;

        while (!state.jacobianSolve) {
            // Clear the existing samples
            state.samples.clear();

            // Create the lambdas
            std::vector<double> lambdas;
            if (lambdaCounter == 0) {
                // Use the initial lamabdas
                lambdas = CreateInitialLambdas();
            } else {
                lambdas = CreateAdditionalLambdas(bestLambda, lambdaDirection);
            }

            for (int entryLambda = 0; entryLambda < lambdas.size(); entryLambda++) {
                // Create a delta vector to hold the parameter correction at the specific delta
                std::vector<double> delta = std::vector<double>(m_pParamGroup->GetNumParams(), 0);

                // Calculate the parameter correction
                for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
                    // Calculate the delta for the parameter
                    if (state.lockedParameters[entryParameter]) {
                        delta[entryParameter] = m_BestAlternative[entryParameter];
                    } else {
                        double parameterDelta =
                            (state.jacobian[m_Iteration][entryParameter] * (m_BestObjective - state.objectivesJacobian[entryParameter])) /
                            (pow(state.jacobian[m_Iteration][entryParameter], 2) * (1 + lambdas[entryLambda]));

                        // Append into the delta vector
                        delta[entryParameter] += parameterDelta + m_BestAlternative[entryParameter];
                    }
                }

                // Enforce lower parameter bounds
                for (int entry = 0; entry < delta.size(); entry++) {
                    if (delta[entry] < lowerValues[entry]) {
                        delta[entry] = lowerValues[entry];
                    }
                }

                // Enforce upper parameter bounds
                for (int entry = 0; entry < delta.size(); entry++) {
                    if (delta[entry] > upperValues[entry]) {
                        delta[entry] = upperValues[entry];
                    }
                }

                // Push into the sample vector for evalation
                state.samples.push_back(delta);
            }

            // Evaluate the line search across the deltas
            // Initialize the objectives for the solve
            objectivesLambda = std::vector<double>(state.samples.size(), INFINITY);

            // Solve the samples
            ManageSingleObjectiveIterations(state.samples, 0, m_pParamGroup->GetNumParams(), objectivesLambda);

            // Adjust additional lambdas if greater than a single lambda is utilized
            if (lambdas.size() > 1 || m_LambdasMinimum > 1) {
                // Determine if more Lambdas are necessary
                // Find the index of the minimum lambda
                int minLambdaIndex = std::min_element(lambdas.begin() + 1, lambdas.end()) - (lambdas.begin() + 1) + 1;

                // Find the index of the maximum lambda
                int maxLambdaIndex = std::max_element(lambdas.begin() + 1, lambdas.end()) - (lambdas.begin() + 1) + 1;

                // Get the index of the current minimum
                double minimumObjectiveIndex = std::min_element(objectivesLambda.begin(), objectivesLambda.end()) - objectivesLambda.begin();
                int minimumObjectiveValue = *std::min_element(objectivesLambda.begin(), objectivesLambda.end());

                // Set the behavior for the next iteration
                if (*std::min_element(objectivesLambda.begin(), objectivesLambda.end()) > m_BestObjective) {
                    // All solutions are greater than the current best. Break from the lambda loop
                    state.jacobianSolve = true;
                } else {
                    // Solution has improved. 
                    if (minLambdaIndex == maxLambdaIndex) {
                        // Solution degenerates in the case of 1 element, but the direction has been previously established.
                        // Keep the direction and upate the best lambda value.
                        bestLambda = lambdas[0];

                    } else if (minimumObjectiveIndex == minLambdaIndex && minLambdaIndex != 0) {
                        // Solution is bound by the minimum lambda
                        lambdaDirection = -1;
                        bestLambda = lambdas[minLambdaIndex];

                    } else if (minimumObjectiveIndex == maxLambdaIndex && maxLambdaIndex != 0) {
                        // Solution is bound by the maximum lambda
                        lambdaDirection = 1;                        
                        bestLambda = lambdas[maxLambdaIndex];

                    } else {
                        // Solution is not bound by lambda. Break from the lambda loop.
                        state.jacobianSolve = true;
                    }
                } 

                // Increment the lambda counter
                lambdaCounter++;

            } else {
                // Direciton has not been established. Transition back to the Jacobian solve.
                state.jacobianSolve = true;
            }
        }

        // Get the best values from the search
        double bestObjectiveIteration;
        int bestObjectiveIndexIteration;
        
        GetBestSingleObjective(objectivesLambda, bestObjectiveIteration, bestObjectiveIndexIteration);
        std::vector<double> bestAlterativeIteration = state.samples[bestObjectiveIndexIteration];

        // Compare to the best result from the gradient operation swap, if needed
        if (bestObjectiveGradient < bestObjectiveIteration) {
            bestObjectiveIteration = bestObjectiveGradient;
            bestAlterativeIteration = bestAlternativeGradient;
        }

        // Calculate the tolerance
        m_ObjectiveTolerance = std::abs((bestObjectiveIteration - m_BestObjective) / m_BestObjective);


        // Set the best alternative from the index
        if (bestObjectiveIteration < m_BestObjective) {
            m_BestObjective = bestObjectiveIteration;
            m_BestAlternative = bestAlterativeIteration;
        }

        // Log the iteration
        // Set the values into the pointer groups
        for (int entryParam = 0; entryParam < m_pParamGroup->GetNumParams(); entryParam++) {
            ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParam);
            temp->SetEstimatedValueTransformed(m_BestAlternative[entryParam]);
        }

        // Write iteration result to the log file, unless a resumed iteration was already recorded before the analysis was interrupted
        if (!(m_bResumed && m_Iteration == m_ResumedIteration && IsIterationRecorded(m_Iteration))) {
            WriteRecord2(m_Iteration, m_BestObjective, m_ObjectiveTolerance, m_pObsGroup, m_pObjFunc, m_pParamGroup);
        }

        // Count the model solves needed to finish an iteration that was interrupted, for the ending metrics
        if (m_bResumed && m_ResumedSolves < 0 && m_Iteration == m_ResumedIteration) {
            m_ResumedSolves = m_NumSolves - m_SolvesAtResume;
        }

        // Increment the generation variable
        m_Iteration++;

        // Determine if the solve should continue
        if (!(m_Iteration < m_NumIterationMaximum && m_StepSize >= m_StepToleranceMaximum)) {
            state.continueIterations = false;
        }

        // Adjust the step size if necessary
        if (m_ObjectiveTolerance <= m_ObjectiveToleranceMaximum && m_StepSize >= m_StepToleranceMaximum) {
            // Reduce the step size
            m_StepSize /= m_StepSizeScaleFactor;
        }

        // Checkpoint the result of the iteration
        WriteCheckpointEvaluated(m_Iteration - 1);

        // Regenerate the jacobian sample matrix
        if (state.continueIterations) {
            // Clear the sample vectors
            state.samples.clear();

            // Clear the objective vectors
            state.lockedParameters.clear();
            state.objectivesJacobian.clear();
            objectivesLambda.clear();

            // Update the samples for the new jacobian location
            CalculateJacobianParameters(m_BestAlternative, lowerValues, upperValues, m_StepSize, m_StepToleranceMaximum, m_DerivativeType, state.samples,
                                        state.lockedParameters);

            // Checkpoint the samples of the next iteration
            WriteCheckpointPending(state.samples, state.lockedParameters, false);

            // Toggle the Jacobian solve to true to continue normal solve proceedures
            state.jacobianSolve = true;
        }
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete && m_Iteration > 0) {
        WriteCheckpointComplete(m_Iteration - 1);
    }

    // Terminate the secondary workers and let the clean up.
    TerminateWorkers();

    //write algorithm metrics
    WriteEndingMetrics();
}

/*
Create the initial lambdas
*/
std::vector<double> LevenbergAlgorithm::CreateInitialLambdas() {
    // Calculate the lambdas based on the number of compute slots
    int numberOfLambdas;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfLambdas);

    if (!m_bSolveOnPrimary) {
        numberOfLambdas--;
    }

    // Override the compute slots with the mimimum number, if greater than the sltos
    if (numberOfLambdas < m_LambdasMinimum) {
        numberOfLambdas = m_LambdasMinimum;
    }

    std::vector<double> lambdas = { 0, 0 };
    int counter = 1;
    while (lambdas.size() < numberOfLambdas) {
        // Append the positive version of the counter into the vector
        lambdas.push_back(counter);

        // Append the negative version of the coutner into the vector
        lambdas.push_back(-counter);

        // Increment the counter
        counter++;
    }

    // Adjust the size of the lambdas to handle the one overage that may result from above
    while (lambdas.size() > numberOfLambdas) {
        lambdas.pop_back();
    }

    // Apply powers of two to the lambdas
    for (int entryLambda = 1; entryLambda < lambdas.size(); entryLambda++) {
        lambdas[entryLambda] = pow(2, lambdas[entryLambda]);
    }
    
    // Return to the calling functions
    return lambdas;
}


/*
Create the supplemental lambdas
*/
std::vector<double> LevenbergAlgorithm::CreateAdditionalLambdas(double lambda, int direction) {

    // Get the factor applied to the current lambda as an initial seed
    int factor = (int)(log(lambda) / log(2));

    // Calculate the number of new lambdas to generate basec on the compute slots
    int numberOfLambdas;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfLambdas);

    if (!m_bSolveOnPrimary) {
        numberOfLambdas--;
    }

    // Make an initial adustment to the factor
    if (direction == -1) {
        factor--;
    } else {
        factor++;
    }

    // Create the additional lambdas
    std::vector<double> lambdas;
    for (int entry = 0; entry < numberOfLambdas; entry++) {
        lambdas.push_back(factor);

        if (direction == -1) {
            factor--;
        } else {
            factor++;
        }
    }

    // Apply powers of two to the lambdas
    for (int entryLambda = 0; entryLambda < lambdas.size(); entryLambda++) {
        lambdas[entryLambda] = pow(2, lambdas[entryLambda]);
    }

    // Return to the calling function
    return lambdas;

}


/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a Levenberg-Marquardt analysis are in the working directory. Static so that the PSO-GML hybrid can check before the
Levenberg-Marquardt phase is created.
**************************************************************************************************************************************************************/
bool LevenbergAlgorithm::CheckpointsExist() {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstGmlIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string LevenbergAlgorithm::CheckpointFilePattern() {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of the current iteration, once its Jacobian samples are created and before they are solved. The file holds:
- The settings of the analysis and the parameters with their bounds, used to reconcile changes to the input file when warm starting.
- The state carried into the iteration: the step size used for the samples, the objective tolerance, and the best solution, which is the base point of the
  samples. The best objective is infinite before the first solve.
- The samples, as a Jacobian record without results. If the base point is solved with the samples (the initial condition in iteration zero), it is the last
  sample and is not part of the record; IncludesBasePoint says so.
The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous iteration is used instead.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointPending(const std::vector<std::vector<double>>& samples, const std::vector<bool>& lockedParameters,
                                                bool includesBasePoint) {

    const std::filesystem::path path = CheckpointPath(m_Iteration);

    // Create the file. A file already present is from an earlier, incomplete attempt at this iteration of the same analysis, since a new analysis does not
    // start while checkpoint files from a previous analysis are present.
    std::ofstream file(path, std::ios::out | std::ios::trunc);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to write the Levenberg-Marquardt checkpoint {}", path.string()).c_str());
        return;
    }

    // Number of MPI processes, which sets the number of lambdas tried in each round of the lambda search
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Identify the file format and the iteration
    file << std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    file << std::format("Iteration {}\n", m_Iteration);
    file << "BeginPending\n";

    // Settings of the analysis, using the keywords of the BeginLevMarAlg block of the input file where there is one
    file << std::format("MaximumIterations {}\n", m_NumIterationMaximum);
    file << std::format("ConvergenceTolerance {}\n", m_ObjectiveToleranceMaximum);
    file << std::format("InitialStepSize {}\n", m_InitialStepSize);              // StepSize of the input file, not the current one
    file << std::format("StepScale {}\n", m_StepSizeScaleFactor);
    file << std::format("StepTolerance {}\n", m_StepToleranceMaximum);
    file << std::format("MinimumLambdas {}\n", m_LambdasMinimum);
    file << std::format("DerivativeType {}\n", DerivativeTypeName(m_DerivativeType));
    file << std::format("NumberOfProcesses {}\n", numberOfMpiProcesses);

    // Parameters and their bounds, in the transformed space used by the samples
    const std::vector<std::string> names = ParameterNames();
    std::vector<double> lowerBounds;
    std::vector<double> upperBounds;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        lowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        upperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }
    file << "Parameters";
    for (const std::string& name : names) { file << ' ' << name; }
    file << '\n';
    file << "LowerBounds " << FormatRoundTrip(lowerBounds) << '\n';
    file << "UpperBounds " << FormatRoundTrip(upperBounds) << '\n';

    // State carried into the iteration
    file << std::format("StepSize {}\n", m_StepSize);
    file << std::format("ObjectiveTolerance {}\n", m_ObjectiveTolerance);
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative " << FormatRoundTrip(m_BestAlternative) << '\n';
    file << "IncludesBasePoint " << (includesBasePoint ? "yes" : "no") << '\n';

    // Samples, without the base point
    const std::vector<std::vector<double>> jacobianSamples(samples.begin(), samples.end() - (includesBasePoint ? 1 : 0));
    WriteJacobianSection(file, MakeJacobianRecord(names, m_BestAlternative, m_BestObjective, m_StepSize, m_DerivativeType, jacobianSamples, lockedParameters),
                         "Samples");

    // Close the section, which marks the file as complete enough to resume from
    file << "EndPending\n";
    file.close();

    // A new iteration has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointJacobian()

Appends the Jacobian of the current iteration to its checkpoint file, once the samples are solved and the Jacobian is calculated. The samples and objectives
are those used by CalculateJacobian2(), without the base point, and the locked flags are those after CalculateJacobian2(). The record ends with EndJacobian;
a record without it is ignored when reading, so the samples are solved again (from the cache, if caching is enabled).
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointJacobian(const std::vector<std::vector<double>>& samples, const std::vector<double>& objectives,
                                                 const std::vector<bool>& lockedParameters, const std::vector<double>& derivatives) {

    const std::filesystem::path path = CheckpointPath(m_Iteration);

    // Append to the file written when the iteration started
    std::ofstream file(path, std::ios::out | std::ios::app);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to update the Levenberg-Marquardt checkpoint {}", path.string()).c_str());
        return;
    }

    // Start on a new line in case an interrupted update left a partial line at the end of the file, then write the record with its results
    file << '\n';
    WriteJacobianSection(file, MakeJacobianRecord(ParameterNames(), m_BestAlternative, m_BestObjective, m_StepSize, m_DerivativeType, samples,
                                                  lockedParameters, objectives, derivatives),
                         "Jacobian");
    file.close();
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the result of an iteration to its checkpoint file, once the lambda search is done, the iteration is recorded and the step size is adjusted: the best
solution, the objective tolerance of the iteration, and the step size for the next iteration. The section ends with EndEvaluated; a section without it is
ignored when reading, so the lambda search is repeated.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointEvaluated(int iteration) {

    const std::filesystem::path path = CheckpointPath(iteration);

    // Append to the file written when the iteration started
    std::ofstream file(path, std::ios::out | std::ios::app);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to update the Levenberg-Marquardt checkpoint {}", path.string()).c_str());
        return;
    }

    // Start on a new line in case an interrupted update left a partial line at the end of the file
    file << "\nBeginEvaluated\n";
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative " << FormatRoundTrip(m_BestAlternative) << '\n';
    file << std::format("ObjectiveTolerance {}\n", m_ObjectiveTolerance);
    file << std::format("StepSize {}\n", m_StepSize);                              // Step size for the next iteration
    file << "EndEvaluated\n";
    file.close();
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final iteration, once the solution loop has ended.
**************************************************************************************************************************************************************/
void LevenbergAlgorithm::WriteCheckpointComplete(int iteration) {

    // Append to the checkpoint of the final iteration
    std::ofstream file(CheckpointPath(iteration), std::ios::out | std::ios::app);

    // Start on a new line in case an interrupted update left a partial line, then mark the analysis as complete
    if (file) {
        file << "\nComplete\n";
        m_bCheckpointComplete = true;
    }
}

/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, or its pending section is incomplete or malformed.

A Jacobian or evaluated section is only used if it is complete and valid, so a file that was interrupted while one was being written is read at the status
of its previous section. If a section was written again after such an interruption, the last complete one is used. An evaluated section only counts after a
Jacobian section, and the completion marker only after an evaluated section.
**************************************************************************************************************************************************************/
std::optional<GmlCheckpoint> LevenbergAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file. The samples are within the pending section.
    enum class Section { None, Pending, Samples, Jacobian, Evaluated };

    // The checkpoint being read, which remembers where it came from
    GmlCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;               // Section the current line belongs to
    bool pendingComplete = false;                  // true once a valid pending section has been closed
    bool pendingValid = true;                      // false if any line of the pending section was malformed
    bool samplesRead = false;                      // true once the samples of the pending section have been read
    std::vector<std::string> block;                // Lines of the samples or Jacobian section being read
    bool evaluatedValid = true;                    // false if any line of the evaluated section being read was malformed
    bool evaluatedComplete = false;                // true once a valid evaluated section follows the Jacobian
    bool complete = false;                         // true if the completion marker follows the last evaluated section

    // Values of the evaluated section being read, kept until the section is known to be complete
    GmlCheckpoint scratch;

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // Lines of the samples and Jacobian sections are kept, and read once the section is closed. Checking this first means a parameter name in the
        // table is never mistaken for a keyword. A new Jacobian section may follow one that was interrupted.
        if ((section == Section::Samples && key != "EndSamples") ||
            (section == Section::Jacobian && key != "EndJacobian" && key != "BeginJacobian")) {
            block.push_back(line);
            continue;
        }

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == kCheckpointHeader) {
            checkpoint.version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Iteration number, which comes before the pending section
        } else if (key == "Iteration" && section == Section::None) {
            const std::optional<int> iteration = values.size() == 1 ? ParseInt(values[0]) : std::nullopt;
            if (!iteration) { return std::nullopt; }
            checkpoint.iteration = *iteration;

        // Pending section markers. The section only counts if every line in it was valid, including the samples.
        } else if (key == "BeginPending") {
            section = Section::Pending;
        } else if (key == "EndPending" && section == Section::Pending) {
            pendingComplete = pendingValid && samplesRead;
            section = Section::None;

        // Samples within the pending section
        } else if (key == "BeginSamples" && section == Section::Pending) {
            block.clear();
            section = Section::Samples;
        } else if (key == "EndSamples" && section == Section::Samples) {
            std::optional<JacobianRecord> samples = ReadJacobianSection(block);
            pendingValid = pendingValid && samples.has_value() && !samples->IsEvaluated();
            if (samples) { checkpoint.samples = std::move(*samples); }
            samplesRead = true;
            section = Section::Pending;

        // Jacobian section. A new section starts from empty, and replaces any earlier one (and the results that followed it) once it is closed.
        } else if (key == "BeginJacobian" && pendingComplete) {
            block.clear();
            section = Section::Jacobian;
        } else if (key == "EndJacobian" && section == Section::Jacobian) {
            std::optional<JacobianRecord> jacobian = ReadJacobianSection(block);
            if (jacobian && jacobian->IsEvaluated()) {
                checkpoint.jacobian = std::move(jacobian);
                evaluatedComplete = false;
                complete = false;
            }
            section = Section::None;

        // Evaluated section markers. Each new section starts from empty, and is only kept once it is closed.
        } else if (key == "BeginEvaluated" && pendingComplete) {
            scratch = GmlCheckpoint{};
            evaluatedValid = true;
            section = Section::Evaluated;
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            // The section counts if every line was valid and it follows a Jacobian section
            if (evaluatedValid && checkpoint.jacobian && !scratch.bestAlternative.empty()) {
                checkpoint.evaluatedBestObjective = scratch.bestObjective;
                checkpoint.evaluatedBestAlternative = std::move(scratch.bestAlternative);
                checkpoint.evaluatedObjectiveTolerance = scratch.objectiveTolerance;
                checkpoint.evaluatedStepSize = scratch.stepSize;
                evaluatedComplete = true;
            }
            complete = false;                                                    // A completion marker must follow this section to count
            section = Section::None;

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete") {
            complete = evaluatedComplete && section == Section::None;

        // Values of the pending section
        } else if (section == Section::Pending) {
            pendingValid = pendingValid && ReadPendingValue(key, values, checkpoint);

        // Values of the evaluated section
        } else if (section == Section::Evaluated) {
            if (key == "BestAlternative") {
                std::optional<std::vector<double>> vector = ParseDoubles(values);
                evaluatedValid = evaluatedValid && vector.has_value();
                if (vector) { scratch.bestAlternative = std::move(*vector); }
            } else {
                const std::optional<double> value = ReadSingle(values);
                evaluatedValid = evaluatedValid && value.has_value();
                if (key == "BestObjective") { scratch.bestObjective = value.value_or(kInfinity); }
                else if (key == "ObjectiveTolerance") { scratch.objectiveTolerance = value.value_or(kInfinity); }
                else if (key == "StepSize") { scratch.stepSize = value.value_or(0.0); }
                else { evaluatedValid = false; }
            }

        // Unexpected content before the pending section is complete means the file is not a usable checkpoint. Afterwards, it is left from an
        // interrupted update and is ignored.
        } else if (!pendingComplete) {
            return std::nullopt;
        }
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || !pendingComplete) { return std::nullopt; }

    // Every vector must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    const auto sized = [numberOfParameters](const auto& vector) { return vector.size() == numberOfParameters; };
    const auto recordConsistent = [&](const JacobianRecord& record) {
        return record.parameterNames == checkpoint.parameterNames && sized(record.basePoint) && sized(record.perturbed);
    };
    const bool consistent =
        numberOfParameters > 0 && sized(checkpoint.lowerBounds) && sized(checkpoint.upperBounds) && sized(checkpoint.bestAlternative) &&
        recordConsistent(checkpoint.samples) &&
        (!checkpoint.jacobian || recordConsistent(*checkpoint.jacobian)) &&
        (!evaluatedComplete || sized(checkpoint.evaluatedBestAlternative));
    if (!consistent) { return std::nullopt; }

    // Status of the file, given by its last complete section
    if (complete) { checkpoint.status = GmlCheckpointStatus::Complete; }
    else if (evaluatedComplete) { checkpoint.status = GmlCheckpointStatus::Evaluated; }
    else if (checkpoint.jacobian) { checkpoint.status = GmlCheckpointStatus::Jacobian; }
    else { checkpoint.status = GmlCheckpointStatus::Pending; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadCheckpoints()

Reads the checkpoints of a previous analysis, from iteration zero up to the most recent usable checkpoint. If the file of the most recent iteration is
incomplete or unreadable, for example because the analysis was interrupted while it was being written, the previous iteration is used instead. Every earlier
iteration must have a finished checkpoint, since the Jacobian of each iteration is rebuilt from them. The analysis stops with an error if no usable
checkpoint is found or an earlier iteration is missing.
**************************************************************************************************************************************************************/
std::vector<GmlCheckpoint> LevenbergAlgorithm::ReadCheckpoints() {

    // Find the checkpoint files and order them by iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, {}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    std::optional<GmlCheckpoint> latest;
    for (auto it = files.rbegin(); it != files.rend() && !latest; ++it) {
        std::optional<GmlCheckpoint> checkpoint = ReadCheckpointFile(it->second);
        if (checkpoint && checkpoint->iteration == it->first) {
            latest = std::move(checkpoint);
        } else {
            // Report the skipped file so the user knows which iteration was used
            std::cout << std::format("Warm start: skipping incomplete checkpoint {}", it->second.filename().string()) << std::endl;
        }
    }

    // Warm start cannot continue without a checkpoint
    if (!latest) {
        StopWithError(std::format("Warm start requested, but no Levenberg-Marquardt checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                  "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Read every earlier iteration, which must be finished
    std::vector<GmlCheckpoint> checkpoints;
    for (int iteration = 0; iteration < latest->iteration; iteration++) {
        // Find the file of the iteration
        const auto match = std::ranges::find(files, iteration, &std::pair<int, std::filesystem::path>::first);
        std::optional<GmlCheckpoint> checkpoint = (match == files.end()) ? std::nullopt : ReadCheckpointFile(match->second);

        // The iteration must have been finished for its Jacobian and result to be used
        if (!checkpoint || checkpoint->iteration != iteration || checkpoint->status < GmlCheckpointStatus::Evaluated) {
            StopWithError(std::format("Warm start: the Levenberg-Marquardt checkpoint of iteration {} ({}) is missing or incomplete, so the analysis cannot "
                                      "be resumed from iteration {}.", iteration, CheckpointPath(iteration).filename().string(), latest->iteration),
                          ERR_FILE_IO);
        }
        checkpoints.push_back(std::move(*checkpoint));
    }

    // The most recent iteration comes last
    checkpoints.push_back(std::move(*latest));
    return checkpoints;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new analysis, and returns the working values of the solution loop. The Jacobian samples of iteration zero are created around the initial parameter
values, which are solved with the samples as the base point (the last sample), and the samples are checkpointed.
**************************************************************************************************************************************************************/
LevenbergAlgorithm::LoopState LevenbergAlgorithm::StartAnalysis(const std::vector<double>& lowerValues, const std::vector<double>& upperValues) {

    // Write the information to the primary log file
    WriteSetup2("LevenbergAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Get the initial values out of the parameter group
    std::vector<double> currentValues;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        currentValues.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetEstimatedValueTransformed());
    }

    // Create the Jacobian samples of iteration zero
    LoopState state;
    CalculateJacobianParameters(currentValues, lowerValues, upperValues, m_StepSize, m_StepToleranceMaximum, m_DerivativeType, state.samples,
                                state.lockedParameters);

    // Set the initial condition as the last sample, solved with the Jacobian samples, and as the best alternative
    state.samples.push_back(currentValues);
    state.includesBasePoint = true;
    m_BestAlternative = currentValues;

    // Start with the solve of the Jacobian samples
    state.jacobianSolve = true;

    // Checkpoint the samples of the first iteration
    WriteCheckpointPending(state.samples, state.lockedParameters, state.includesBasePoint);
    return state;
}

/**************************************************************************************************************************************************************
RestoreCheckpoints()

Restores the analysis from the checkpoints of every iteration, and returns the state of the solution loop. The Jacobian of each finished iteration is
rebuilt, so that the Jacobian array matches an analysis that was not interrupted. The analysis then resumes from the last complete section of the most
recent checkpoint:
- Pending:   the samples are solved (from the cache, if caching is enabled).
- Jacobian:  the Jacobian is restored, and the lambda search is started.
- Evaluated: the samples of the next iteration are created, if the analysis continues under the current settings.
- Complete:  as for Evaluated. No further model solves are made unless MaximumIterations was raised or StepTolerance lowered.

The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are reconciled and reported:
- Settings take their values from the current input file, except the step size, which continues from the checkpoint.
- If the bounds changed, the best solution is moved inside the new bounds. A moved best solution is solved again with the next samples.
- If the bounds or the derivative type changed, the samples of an unfinished iteration are created again (and its Jacobian, if any, is discarded).
**************************************************************************************************************************************************************/
LevenbergAlgorithm::LoopState LevenbergAlgorithm::RestoreCheckpoints(const std::vector<GmlCheckpoint>& checkpoints, const std::vector<double>& lowerValues,
                                                                     const std::vector<double>& upperValues) {

    const GmlCheckpoint& latest = checkpoints.back();
    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} ({})", latest.file.filename().string(), CheckpointStatusName(latest.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, in every checkpoint for the vectors to have the same meaning
    const std::vector<std::string> names = ParameterNames();
    for (const GmlCheckpoint& checkpoint : checkpoints) {
        if (checkpoint.parameterNames != names) {
            StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                      "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
        }
    }

    // Working values of the solution loop
    LoopState state;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (latest.maximumIterations != m_NumIterationMaximum) {
        note(std::format("MaximumIterations changed from {} to {}", latest.maximumIterations, m_NumIterationMaximum));
    }
    if (latest.convergenceTolerance != m_ObjectiveToleranceMaximum) {
        note(std::format("ConvergenceTolerance changed from {} to {}", latest.convergenceTolerance, m_ObjectiveToleranceMaximum));
    }
    if (latest.stepScale != m_StepSizeScaleFactor) {
        note(std::format("StepScale changed from {} to {}", latest.stepScale, m_StepSizeScaleFactor));
    }
    if (latest.stepTolerance != m_StepToleranceMaximum) {
        note(std::format("StepTolerance changed from {} to {}", latest.stepTolerance, m_StepToleranceMaximum));
    }
    if (latest.minimumLambdas != m_LambdasMinimum) {
        note(std::format("MinimumLambdas changed from {} to {}", latest.minimumLambdas, m_LambdasMinimum));
    }

    // The step size is reduced as the analysis progresses, so it continues from the checkpoint
    if (latest.initialStepSize != m_InitialStepSize) {
        note(std::format("StepSize changed from {} to {}. The analysis continues with the step size of the checkpoint", latest.initialStepSize,
                         m_InitialStepSize));
    }

    // The number of processes sets the lambdas tried in each round of the lambda search
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
    if (latest.numberOfProcesses != numberOfMpiProcesses) {
        note(std::format("The number of processes changed from {} to {}, which changes the lambdas tried in the lambda search", latest.numberOfProcesses,
                         numberOfMpiProcesses));
    }

    // The derivative type and the bounds decide the samples
    const bool derivativeChanged = latest.derivativeType != m_DerivativeType;
    if (derivativeChanged) {
        note(std::format("DerivativeType changed from {} to {}", DerivativeTypeName(latest.derivativeType), DerivativeTypeName(m_DerivativeType)));
    }
    const bool boundsChanged = latest.lowerBounds != lowerValues || latest.upperBounds != upperValues;
    if (boundsChanged) {
        note("Parameter bounds changed");
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Jacobian of each finished iteration
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Every iteration before the most recent one is finished. The most recent one is added below if it is finished; an unfinished one adds its Jacobian
    // when it is restored or solved.
    for (std::size_t entry = 0; entry + 1 < checkpoints.size(); entry++) {
        state.jacobian.push_back(checkpoints[entry].jacobian->derivatives);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the most recent iteration
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool finished = latest.status == GmlCheckpointStatus::Evaluated || latest.status == GmlCheckpointStatus::Complete;
    m_Iteration = latest.iteration;
    if (finished) {
        state.jacobian.push_back(latest.jacobian->derivatives);
    }

    // A completed analysis stays marked as complete unless a new iteration is started (WriteCheckpointPending() clears the flag)
    m_bCheckpointComplete = (latest.status == GmlCheckpointStatus::Complete);

    if (finished) {
        // Results of the iteration
        m_BestObjective = latest.evaluatedBestObjective;
        m_BestAlternative = latest.evaluatedBestAlternative;
        m_ObjectiveTolerance = latest.evaluatedObjectiveTolerance;
        m_StepSize = latest.evaluatedStepSize;
    } else {
        // State carried into the iteration. Once the Jacobian is calculated, its base objective includes the solve of the base point in iteration zero.
        m_StepSize = latest.stepSize;
        m_ObjectiveTolerance = latest.objectiveTolerance;
        m_BestObjective = latest.jacobian ? latest.jacobian->baseObjective : latest.bestObjective;
        m_BestAlternative = latest.bestAlternative;
    }

    // Move the best solution inside the current bounds. A moved solution has not been solved, so it is solved with the next samples.
    bool moved = false;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        const double value = std::clamp(m_BestAlternative[entryParameter], lowerValues[entryParameter], upperValues[entryParameter]);
        moved = moved || value != m_BestAlternative[entryParameter];
        m_BestAlternative[entryParameter] = value;
    }
    if (moved) {
        note("The best solution was outside the new parameter bounds and was moved inside them. It is solved again with the next Jacobian samples");
    }

    // Set the best solution into the parameter group, which is used when the analysis is recorded and reported
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(m_BestAlternative[entryParameter]);
    }

    // Creates the samples of the current iteration at the best solution, and checkpoints them. The base point is solved with the samples if it has not been
    // solved at its current location.
    const auto createSamples = [&](bool includesBasePoint) {
        state.samples.clear();
        state.lockedParameters.clear();
        CalculateJacobianParameters(m_BestAlternative, lowerValues, upperValues, m_StepSize, m_StepToleranceMaximum, m_DerivativeType,
                                    state.samples, state.lockedParameters);
        state.includesBasePoint = includesBasePoint;
        if (includesBasePoint) {
            // The objective of the base point is not known until it is solved, as at the start of the analysis
            m_BestObjective = kInfinity;
            state.samples.push_back(m_BestAlternative);
        }
        state.jacobianSolve = true;
        WriteCheckpointPending(state.samples, state.lockedParameters, state.includesBasePoint);
    };

    if (!finished && (boundsChanged || derivativeChanged)) {
        // The samples of the unfinished iteration no longer match the setup, so create them again
        note(std::format("The Jacobian samples of iteration {} were created again for the new setup", m_Iteration));
        createSamples(moved || !std::isfinite(m_BestObjective));

    } else if (latest.status == GmlCheckpointStatus::Jacobian) {
        // Restore the Jacobian of the iteration and go straight to the lambda search
        state.samples = JacobianSampleLocations(*latest.jacobian);
        state.objectivesJacobian = JacobianSampleObjectives(*latest.jacobian);
        state.lockedParameters = latest.jacobian->locked;
        state.jacobian.push_back(latest.jacobian->derivatives);
        if (m_DerivativeType == FIRST_CENTRAL) {
            ReduceCentralSamples(state.samples, state.objectivesJacobian);
        }
        state.jacobianSolve = false;

    } else if (latest.status == GmlCheckpointStatus::Pending) {
        // Restore the samples of the iteration, to be solved
        state.samples = JacobianSampleLocations(latest.samples);
        state.lockedParameters = latest.samples.locked;
        state.includesBasePoint = latest.includesBasePoint;
        if (state.includesBasePoint) {
            state.samples.push_back(m_BestAlternative);
        }
        state.jacobianSolve = true;

    } else {
        // The iteration is finished. Continue with the next one if the current settings allow it, using the same test as the solution loop (which uses the
        // step size of the finished iteration).
        m_Iteration = latest.iteration + 1;
        state.continueIterations = m_Iteration < m_NumIterationMaximum && latest.stepSize >= m_StepToleranceMaximum;
        if (state.continueIterations) {
            createSamples(moved);
        }
    }

    // Remember how the analysis resumed, for the ending metrics
    m_bResumed = true;
    m_ResumedIteration = latest.iteration;
    m_ResumedStatus = latest.status;

    // Return the state of the solution loop to the calling function
    return state;
}


/******************************************************************************
WriteMetrics()

Write out algorithm metrics and setup.
******************************************************************************/
void LevenbergAlgorithm::WriteStartingMetrics(void) {

    // Open the log file. A FILE* is used because the parameter group writes its column names through one.
    std::FILE* pFile = std::fopen(kOutputFile.data(), "a");
    if (pFile == nullptr) { return; }

    // Log the algorithm setup information
    std::string text = "Algorithm         : Levenberg-Marquardt\n";
    text += std::format("Max Iterations    : {}\n", m_NumIterationMaximum);
    text += std::format("Objective Tolerance : {:f}\n", m_ObjectiveToleranceMaximum);
    text += std::format("Step Tolerance   : {:f}\n", m_StepToleranceMaximum);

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
void LevenbergAlgorithm::WriteEndingMetrics(void) {
    // TODO: Move htis to the write utility class

    // Open the log file. A FILE* is used because the optimal solution is written through one.
    std::FILE* pFile = std::fopen(kOutputFile.data(), "a");
    if (pFile == nullptr) { return; }

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    std::string metrics = "\nAlgorithm Metrics\n";
    metrics += "Algorithm               : Levenberg-Marquardt\n";
    metrics += std::format("Actual Objective Convergence  : {:E}\n", m_ObjectiveTolerance);
    metrics += std::format("Actual Step Convergence       : {:f}\n", m_StepSize * m_StepSizeScaleFactor);
    metrics += std::format("Actual Iterations      : {}\n", m_Iteration);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the analysis resumed from, and the state of its checkpoint
        metrics += std::format("Warm Start              : Resumed from iteration {} ({})\n", m_ResumedIteration, CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish an interrupted iteration. Solves found in the cache are not counted.
        if (m_ResumedSolves >= 0) {
            metrics += std::format("Warm Start Model Solves : {} model solves to finish iteration {}\n", m_ResumedSolves, m_ResumedIteration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& note : m_WarmStartNotes) {
            metrics += std::format("Warm Start Note         : {}\n", note);
        }
    }
    std::fputs(metrics.c_str(), pFile);

    // Report if the analysis converged
    if (m_ObjectiveTolerance <= m_ObjectiveToleranceMaximum) {
        std::fputs("Algorithm successfully converged on a solution\n", pFile);
    } else {
        std::fputs("Algorithm failed to converge on a solution, more iterations may be needed\n", pFile);
    }

    // Close the log file
    std::fclose(pFile);
}

/******************************************************************************
LEV_Program()

Create a model and solve using the Levenber-Marquardt algorithm.
******************************************************************************/
void LEV_Program(int argc, StringType argv[]) {
   
    // Get the rank of the process 
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine the behavior based on rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        // Create the LM algorithm
        LevenbergAlgorithm* LM = new LevenbergAlgorithm();

        // Begin the primary worker operations. This transfers information to the secondary workers and manages the solution process
        LM->Optimize();

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine
        // Create and setup the secondary worker, telling it to configure from MPI
        ModelWorker worker = ModelWorker(true);

        // Start the work in the processor 
        worker.WorkMPI();

        // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
    }

} 
