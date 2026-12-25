// Include the class header
#include "SteepDescAlgorithm.h"

// Include custom classes
#include "ReadUtility.h"                                                // Shared functions for reading checkpoints

// Include C++ classes
#include <algorithm>                                                    // std::clamp, std::max and std::min_element
#include <cmath>                                                        // std::fabs
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <sstream>                                                      // std::ostringstream, for writing Jacobian records
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <utility>                                                      // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants and helpers

The analysis is checkpointed to one file per iteration, OstSteepIteration_<i>.txt. Values are written in their shortest round-trip form so that a restored
analysis is identical to the analysis that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();   // Objective of an alternative that has not been solved
constexpr std::size_t kConvergenceIterations = 3;                       // Successive iterations that must meet the convergence value
constexpr int kMaxLineSearchRounds = 8;                                 // Maximum number of rounds in each line search
constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstSteepIteration_";      // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichSteepCheckpoint"; // First keyword of every checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of an iteration.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int iteration) {
    return NumberedFilePath(kCheckpointStem, iteration, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(SteepCheckpointStatus status) {
    switch (status) {
        case SteepCheckpointStatus::Pending: return "pending";
        case SteepCheckpointStatus::Jacobian: return "jacobian";
        case SteepCheckpointStatus::Evaluated: return "evaluated";
        default: return "complete";
    }
}

/**************************************************************************************************************************************************************
FormatValues()

Returns a keyword and its values as one line. A list without values is written as the keyword alone.
**************************************************************************************************************************************************************/
std::string FormatValues(std::string_view keyword, const std::vector<double>& values) {
    return std::format("{}{}{}\n", keyword, values.empty() ? "" : " ", FormatRoundTrip(values));
}

/**************************************************************************************************************************************************************
FormatState()

Returns the lines that describe the state carried between iterations, for the pending and evaluated sections.
**************************************************************************************************************************************************************/
std::string FormatState(const SteepState& state) {

    // Best solution
    std::string text = std::format("BestObjective {}\n", state.bestObjective);
    text += FormatValues("BestAlternative", state.bestAlternative);

    // Progress of the search
    text += std::format("StepScale {}\n", state.stepScale);
    text += FormatValues("ObjectiveChanges", state.objectiveChanges);

    // Counters reported in the ending metrics
    text += std::format("UpperViolations {}\n", state.upperViolations);
    text += std::format("LowerViolations {}\n", state.lowerViolations);
    return text;
}

/**************************************************************************************************************************************************************
ReadStateValue()

Reads a line written by FormatState(). Returns false if the keyword is not part of the state or its value is malformed.
**************************************************************************************************************************************************************/
bool ReadStateValue(const std::string& key, std::span<const std::string> values, SteepState& state) {

    // Lines holding a list of values
    if (key == "BestAlternative" || key == "ObjectiveChanges") {
        std::optional<std::vector<double>> list = ParseDoubles(values);
        if (!list) { return false; }
        ((key == "BestAlternative") ? state.bestAlternative : state.objectiveChanges) = std::move(*list);
        return true;
    }

    // All other lines hold a single number
    const std::optional<double> value = (values.size() == 1) ? ParseDouble(values[0]) : std::nullopt;
    if (!value) { return false; }

    // Store the value in the matching field
    if (key == "BestObjective") { state.bestObjective = *value; }
    else if (key == "StepScale") { state.stepScale = *value; }
    else if (key == "UpperViolations") { state.upperViolations = static_cast<int>(*value); }
    else if (key == "LowerViolations") { state.lowerViolations = static_cast<int>(*value); }
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a settings, parameter or state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, SteepCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return !values.empty();
    }

    // Bounds hold one value per parameter
    if (key == "LowerBounds" || key == "UpperBounds") {
        std::optional<std::vector<double>> bounds = ParseDoubles(values);
        if (!bounds) { return false; }
        ((key == "LowerBounds") ? checkpoint.lowerBounds : checkpoint.upperBounds) = std::move(*bounds);
        return true;
    }

    // Settings of the analysis, which hold a single number
    const std::optional<double> value = (values.size() == 1) ? ParseDouble(values[0]) : std::nullopt;
    if (key == "MaxIterations") { checkpoint.maxIterations = static_cast<int>(value.value_or(0)); }
    else if (key == "ConvergenceVal") { checkpoint.convergenceValue = value.value_or(0); }
    else if (key == "NumSearchPoints") { checkpoint.numSearchPoints = static_cast<int>(value.value_or(0)); }
    else if (key == "NumberOfProcesses") { checkpoint.numberOfProcesses = static_cast<int>(value.value_or(0)); }

    // Any other line has to be part of the state carried into the iteration
    else { return ReadStateValue(key, values, checkpoint.state); }
    return value.has_value();
}

/**************************************************************************************************************************************************************
LargestMagnitude()

Returns the largest magnitude of the components of a gradient, or zero if there are none.
**************************************************************************************************************************************************************/
double LargestMagnitude(const std::vector<double>& gradient) {
    double largest = 0.00;
    for (double component : gradient) {
        // The comparison ignores components that are not a number
        if (fabs(component) > largest) { largest = fabs(component); }
    }
    return largest;
}

} // namespace

/******************************************************************************
CTOR()

Initializes parameters to reasonable defaults, then overrides them with the
contents of the BeginSteepDescAlg/EndSteepDescAlg configuration block, if
present.
******************************************************************************/
SteepDescAlgorithm::SteepDescAlgorithm(void) {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    //read in algorithm parameters
    pFile = fopen(inputFilename, "r");
    if (pFile != NULL) {
        if (CheckToken(pFile, "BeginSteepDescAlg", inputFilename) == true) {
            FindToken(pFile, "EndSteepDescAlg", inputFilename);
            rewind(pFile);

            FindToken(pFile, "BeginSteepDescAlg", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);
            while (strstr(line, "EndSteepDescAlg") == NULL) {
                if (strstr(line, "ConvergenceVal") != NULL) {
                    // Convergence value: searches halt when the relative reduction over
                    // three successive iterations is less than this value
                    sscanf(line, "%s %lf", tmp, &m_ConvVal);

                } else if (strstr(line, "MaxIterations") != NULL) {
                    // Maximum number of iterations in the overall method
                    sscanf(line, "%s %d", tmp, &m_MaxIter);

                } else if (strstr(line, "NumSearchPoints") != NULL) {
                    // Number of candidate step sizes to evaluate in parallel per line-search round.
                    // If unspecified (or <= 0), the number of available MPI workers is used instead.
                    sscanf(line, "%s %d", tmp, &m_NumSearchPoints);

                } else {
                    sprintf(tmp, "Unknown token: %s", line);
                    LogError(ERR_FILE_IO, tmp);
                }

                line = GetNxtDataLine(pFile, inputFilename);
            }
        } else {
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    } else {
        LogError(ERR_FILE_IO, "Using default algorithm setup.");
    }

    IncCtorCount();
}/* end CTOR */

/******************************************************************************
Destroy()

Frees up memory used by the algorithm.
******************************************************************************/
void SteepDescAlgorithm::Destroy(void) {
    IncDtorCount();
}/* end Destroy() */

/******************************************************************************
CreateInitialStepMultipliers()

Builds the initial batch of candidate step-size multipliers to try along the
current search direction. Multipliers are a symmetric, geometric (base-2)
spread around the current step scale (m_CurStepScale), e.g. for 5 points:
   { scale/4, scale/2, scale, scale*2, scale*4 }

The batch size defaults to the number of available MPI workers (so that a
full round of trials completes in a single parallel pass), but can be
overridden via the NumSearchPoints configuration token.
******************************************************************************/
std::vector<double> SteepDescAlgorithm::CreateInitialStepMultipliers(void) {

    int numPoints = m_NumSearchPoints;
    if (numPoints <= 0) {
        MPI_Comm_size(MPI_COMM_WORLD, &numPoints);
        if (!m_bSolveOnPrimary) { numPoints--; }
    }
    if (numPoints < 3) { numPoints = 3; } //need at least 3 points to distinguish an edge from an interior minimum

    std::vector<double> multipliers;
    int half = numPoints / 2;
    for (int entry = 0; entry < numPoints; entry++) {
        int exponent = entry - half;
        multipliers.push_back(m_CurStepScale * pow(2.0, (double)exponent));
    }

    return multipliers;
}/* end CreateInitialStepMultipliers() */

/******************************************************************************
CreateAdditionalStepMultipliers()

Builds a follow-up batch of candidate step-size multipliers that extends
beyond the edge of the previous batch, in the given direction (+1 to grow the
step further, -1 to shrink it). This mirrors the parallel expansion pattern
used by LevenbergAlgorithm::CreateAdditionalLambdas().
******************************************************************************/
std::vector<double> SteepDescAlgorithm::CreateAdditionalStepMultipliers(double edgeMultiplier, int direction) {

    int numPoints = m_NumSearchPoints;
    if (numPoints <= 0) {
        MPI_Comm_size(MPI_COMM_WORLD, &numPoints);
        if (!m_bSolveOnPrimary) { numPoints--; }
    }
    if (numPoints < 1) { numPoints = 1; }

    std::vector<double> multipliers;
    for (int entry = 1; entry <= numPoints; entry++) {
        multipliers.push_back(edgeMultiplier * pow(2.0, direction * (double)entry));
    }

    return multipliers;
}/* end CreateAdditionalStepMultipliers() */

/******************************************************************************
CreateLineSearchSamples()

Given a base point and a (normalized) search direction, constructs one
candidate parameter set per step-size multiplier: base + multiplier*dir.
Candidates that would fall outside of the parameter bounds are pulled back to
the midpoint between the base value and the violated bound (matching the
boundary-handling behavior of the legacy implementation), and the
corresponding violation counter is incremented.
******************************************************************************/
std::vector<std::vector<double>> SteepDescAlgorithm::CreateLineSearchSamples(std::vector<double> const & basePoint, std::vector<double> const & searchDir,
                                                                              std::vector<double> const & multipliers) {
    std::vector<std::vector<double>> samples;

    for (int entryMultiplier = 0; entryMultiplier < multipliers.size(); entryMultiplier++) {
        std::vector<double> candidate = basePoint;

        for (int entryParameter = 0; entryParameter < basePoint.size(); entryParameter++) {
            double tst = basePoint[entryParameter] + (multipliers[entryMultiplier] * searchDir[entryParameter]);

            if (tst > m_UpperBounds[entryParameter]) {
                tst = (basePoint[entryParameter] + m_UpperBounds[entryParameter]) / 2.00;
                m_NumUprViols++;
            }
            if (tst < m_LowerBounds[entryParameter]) {
                tst = (basePoint[entryParameter] + m_LowerBounds[entryParameter]) / 2.00;
                m_NumLwrViols++;
            }

            candidate[entryParameter] = tst;
        }

        samples.push_back(candidate);
    }

    return samples;
}/* end CreateLineSearchSamples() */

/**************************************************************************************************************************************************************
Optimize()

Optimize the objective function using the Steepest Descent algorithm.

The analysis is checkpointed every iteration. When warm starting, the previous model solves are loaded into the cache and the analysis resumes from the most
recent checkpoint. The cache is only checked if caching is enabled in the input file; otherwise model solves that were interrupted are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<SteepCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable Steepest Descent checkpoint ({}) was found in {}. Warm start requires a previous "
                                      "analysis run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();
        m_SolvesAtResume = m_NumSolves;

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous Steepest Descent analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Get the current parameter bounds out of the parameter group
    for (int entry = 0; entry < m_pParamGroup->GetNumParams(); entry++) {
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entry);
        m_LowerBounds.push_back(parameter->GetLowerBoundTransformed());
        m_UpperBounds.push_back(parameter->GetUpperBoundTransformed());
    }

    // Working values of the solution loop, from a new analysis or restored from the checkpoint
    LoopState state = m_bWarmStart ? RestoreCheckpoint(std::move(*checkpoint)) : StartAnalysis();

    // Solve the starting point: the initial parameter values, or a best solution that a warm start moved inside new bounds
    if (state.solveBasePoint) {
        SolveBasePoint();

        // This finishes iteration zero. It also replaces the result of a finished analysis that has no iterations left.
        if (state.recordBasePoint) {
            RecordIteration(0.0);
            WriteCheckpointEvaluated();
        }
    }

    // Main loop. A finished analysis that was resumed without more iterations goes straight past it.
    while (state.continueIterations) {

        // Start the next iteration, unless an interrupted one is being finished
        if (state.startIteration) {
            m_Iteration++;
            CreateGradientSamples(state);
            WriteCheckpointPending(state);
        }

        // Gradient phase: estimate the gradient using a single parallel batch of finite-difference evaluations
        if (state.solveGradient) {
            SolveGradient(state);
        }

        // Line search phase: find the best step along the negative of the gradient
        std::vector<double> bestLineAlternative = m_BestAlternative;
        const double bestLineObjective = SearchLine(state, bestLineAlternative);

        // Compute the relative reduction for this iteration
        const double dObjFunc = fabs((m_BestObjective - bestLineObjective) / (m_BestObjective + NEARLY_ZERO));

        // Update the best solution, if improved
        if (bestLineObjective < m_BestObjective) {
            m_BestObjective = bestLineObjective;
            m_BestAlternative = bestLineAlternative;
        }

        // Track the relative reductions that are used to check convergence
        m_dObjFuncHistory.push_back(dObjFunc);
        if (m_dObjFuncHistory.size() > kConvergenceIterations) {
            m_dObjFuncHistory.erase(m_dObjFuncHistory.begin());
        }

        // Write the iteration result to the log file, then checkpoint it
        RecordIteration(dObjFunc);
        WriteCheckpointEvaluated();

        // Continue with a new iteration, unless the analysis is finished
        state.continueIterations = KeepIterating(state.gradient);
        state.startIteration = true;
        state.solveGradient = true;
        state.restoredRounds.clear();
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Terminate the secondary workers and let them clean up.
    TerminateWorkers();

    //write algorithm metrics
    WriteEndingMetrics();
}/* end Optimize() */

/**************************************************************************************************************************************************************
SolveBasePoint()

Solves the best solution at its current location, which starts the search or follows a best solution that was moved.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::SolveBasePoint(void) {

    std::vector<double> objectives(1, kInfinity);
    ManageSingleObjectiveIterations({ m_BestAlternative }, 0, m_pParamGroup->GetNumParams(), objectives);
    m_BestObjective = objectives[0];
}

/**************************************************************************************************************************************************************
CreateGradientSamples()

Creates the finite-difference samples used to estimate the gradient at the best solution. Parameters that cannot be perturbed are locked for the iteration.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::CreateGradientSamples(LoopState& state) {

    state.samples.clear();
    state.lockedParameters.clear();
    CalculateJacobianParameters(m_BestAlternative, m_LowerBounds, m_UpperBounds, m_StepSize, m_StepToleranceMaximum, m_DerivativeType, state.samples,
                                state.lockedParameters);
}

/**************************************************************************************************************************************************************
SolveGradient()

Solves the gradient samples in parallel, calculates the gradient from their objectives, and checkpoints it.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::SolveGradient(LoopState& state) {

    // Solve the samples
    std::vector<double> objectives(state.samples.size(), kInfinity);
    ManageSingleObjectiveIterations(state.samples, 0, m_pParamGroup->GetNumParams(), objectives);

    // Calculate the gradient. This may lock more parameters.
    std::vector<std::vector<double>> jacobian;
    CalculateJacobian2(m_BestAlternative, m_BestObjective, objectives, state.samples, m_DerivativeType, state.lockedParameters, jacobian);
    state.gradient = jacobian.back();

    // Checkpoint the gradient, which marks the samples as finished
    WriteCheckpointJacobian(state, objectives);
}

/**************************************************************************************************************************************************************
SearchLine()

Searches along the negative of the gradient for the best step size. Each round evaluates a batch of step sizes in parallel. The batch is extended toward the
edge that improves upon the current best, until an interior optimum is found or no improving direction can be found.

Rounds restored from a checkpoint are not solved again, as long as the search still asks for the same step sizes. Returns the best objective, which is the
current best if no step improves on it, and sets the matching solution. The step size that starts the next line search is also updated.
**************************************************************************************************************************************************************/
double SteepDescAlgorithm::SearchLine(LoopState& state, std::vector<double>& bestLineAlternative) {

    double bestLineObjective = m_BestObjective;

    // There is no direction to search if the gradient is zero
    const double maxAbsGrad = LargestMagnitude(state.gradient);
    if (!(maxAbsGrad > NEARLY_ZERO)) {
        return bestLineObjective;
    }

    // Build the normalized descent direction: the negative gradient, scaled so that the largest-magnitude component is 1.00
    std::vector<double> searchDir(state.gradient.size());
    for (std::size_t entry = 0; entry < state.gradient.size(); entry++) {
        searchDir[entry] = (-1.00 * state.gradient[entry]) / maxAbsGrad;
    }

    // Initialize the step scale from the average range of the unlocked parameters, if not already set
    if (m_CurStepScale <= 0.00) {
        double sumRange = 0.00;
        int rangeCount = 0;
        for (std::size_t entry = 0; entry < state.lockedParameters.size(); entry++) {
            if (!state.lockedParameters[entry]) {
                sumRange += (m_UpperBounds[entry] - m_LowerBounds[entry]);
                rangeCount++;
            }
        }
        m_CurStepScale = (rangeCount > 0) ? (0.05 * (sumRange / rangeCount)) : 0.05;
    }

    // Start with a batch of step sizes around the step scale
    double bestMultiplierUsed = m_CurStepScale;
    std::vector<double> multipliers = CreateInitialStepMultipliers();

    int lineSearchRound = 0;
    bool lineSearchDone = false;
    while (!lineSearchDone) {
        const std::vector<std::vector<double>> lineSamples = CreateLineSearchSamples(m_BestAlternative, searchDir, multipliers);

        // Use the objectives of a restored round if it tried the same step sizes. Otherwise it no longer applies, and neither do those after it.
        std::vector<double> lineObjectives(lineSamples.size(), kInfinity);
        const std::size_t roundIndex = lineSearchRound;
        if (roundIndex < state.restoredRounds.size() && state.restoredRounds[roundIndex].multipliers == multipliers) {
            lineObjectives = state.restoredRounds[roundIndex].objectives;
        } else {
            // Solve the round, then checkpoint it
            state.restoredRounds.clear();
            ManageSingleObjectiveIterations(lineSamples, 0, m_pParamGroup->GetNumParams(), lineObjectives);
            WriteCheckpointLineSearch(lineSearchRound, { multipliers, lineObjectives });
        }

        // Find the best step size of the round
        double roundBestObjective;
        int roundBestIndex;
        GetBestSingleObjective(lineObjectives, roundBestObjective, roundBestIndex);

        // Keep it if it improves on the line search so far
        if (roundBestObjective < bestLineObjective) {
            bestLineObjective = roundBestObjective;
            bestLineAlternative = lineSamples[roundBestIndex];
            bestMultiplierUsed = multipliers[roundBestIndex];
        }

        lineSearchRound++;

        // Stop if there is a single step size to compare, or the maximum number of rounds is reached
        if (multipliers.size() <= 1 || lineSearchRound >= kMaxLineSearchRounds) {
            break;
        }

        // Find the edges of the batch
        const int minIdx = static_cast<int>(std::min_element(multipliers.begin(), multipliers.end()) - multipliers.begin());
        const int maxIdx = static_cast<int>(std::max_element(multipliers.begin(), multipliers.end()) - multipliers.begin());

        if (roundBestObjective >= m_BestObjective) {
            // No improvement found this round.
            if (roundBestIndex == minIdx) {
                // The least-bad trial is at the smallest step tried; try smaller steps once more.
                multipliers = CreateAdditionalStepMultipliers(multipliers[minIdx], -1);
            } else {
                // No improving direction found at this scale; stop searching.
                lineSearchDone = true;
            }
        } else if (roundBestIndex == maxIdx) {
            // Still improving at the largest step tried; extend further.
            multipliers = CreateAdditionalStepMultipliers(multipliers[maxIdx], 1);
        } else if (roundBestIndex == minIdx) {
            // Improvement found only at the smallest step tried; try smaller steps.
            multipliers = CreateAdditionalStepMultipliers(multipliers[minIdx], -1);
        } else {
            // Improvement found at an interior point; accept.
            lineSearchDone = true;
        }
    }

    // Adapt the step scale for the next iteration's line search
    if (bestLineObjective < m_BestObjective) {
        m_CurStepScale = bestMultiplierUsed;
    } else {
        m_CurStepScale = m_CurStepScale / 4.00;
    }

    return bestLineObjective;
}/* end SearchLine() */

/**************************************************************************************************************************************************************
KeepIterating()

Returns true if the analysis should continue after the current iteration, under the current settings. It ends once the relative reductions of the last three
successive iterations are all below the convergence value, the maximum number of iterations is reached, or the gradient is zero.
**************************************************************************************************************************************************************/
bool SteepDescAlgorithm::KeepIterating(const std::vector<double>& gradient) {

    // Convergence needs a full history of relative reductions
    bool converged = false;
    if (m_dObjFuncHistory.size() == kConvergenceIterations) {
        const double maxRecentChange = *std::max_element(m_dObjFuncHistory.begin(), m_dObjFuncHistory.end());
        converged = maxRecentChange < m_ConvVal;
    }

    return !(converged || m_Iteration >= m_MaxIter || LargestMagnitude(gradient) <= NEARLY_ZERO);
}

/**************************************************************************************************************************************************************
RecordIteration()

Sets the best solution into the parameter group and writes the current iteration to the output file. The iteration being finished by a warm start is not written
again if it was already recorded before the interruption.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::RecordIteration(double objectiveChange) {

    // Set the best values into the parameter group, which is used for the record and the final results
    for (int entryParam = 0; entryParam < m_pParamGroup->GetNumParams(); entryParam++) {
        m_pParamGroup->GetParamPtr(entryParam)->SetEstimatedValueTransformed(m_BestAlternative[entryParam]);
    }

    // Only an iteration that was interrupted can already have a record. A finished one is only recorded again if its result was replaced.
    const bool interrupted = m_bResumed && m_Iteration == m_ResumedIteration && m_ResumedStatus < SteepCheckpointStatus::Evaluated;
    if (!interrupted || !IsIterationRecorded(m_Iteration)) {
        WriteRecord2(m_Iteration, m_BestObjective, objectiveChange, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }

    // Count the model solves needed to finish the interrupted iteration, for the ending metrics
    if (interrupted) {
        m_ResumedSolves = m_NumSolves - m_SolvesAtResume;
    }
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new analysis from the initial parameter values, and returns the working values of the solution loop. Iteration zero solves the initial values.
**************************************************************************************************************************************************************/
SteepDescAlgorithm::LoopState SteepDescAlgorithm::StartAnalysis(void) {

    // Write setup and starting metrics
    WriteSetup2("SteepestDescent", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Get the initial parameter values out of the parameter group
    m_BestAlternative.clear();
    for (int entry = 0; entry < m_pParamGroup->GetNumParams(); entry++) {
        m_BestAlternative.push_back(m_pParamGroup->GetParamPtr(entry)->GetEstimatedValueTransformed());
    }
    m_BestObjective = kInfinity;

    // Solve the initial values first
    LoopState state;
    state.solveBasePoint = true;
    state.recordBasePoint = true;

    // Checkpoint the start of iteration zero
    WriteCheckpointPending(state);
    return state;
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the analysis from the most recent checkpoint, and returns the working values of the solution loop. The analysis resumes from the last complete section:
- Pending:   the gradient samples are solved (or the initial values, in iteration zero).
- Jacobian:  the gradient is restored, and the line search continues after the rounds that were finished.
- Evaluated: the next iteration is started, if the analysis continues under the current settings.
- Complete:  as for Evaluated. No model solves are made unless MaxIterations was raised or ConvergenceVal lowered.

The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are reconciled and reported:
- Settings take their values from the current input file.
- If the bounds changed, an unfinished iteration is started again, and an analysis that had converged continues, because convergence was judged with the old
  bounds. A best solution outside the new bounds is moved inside them and solved again.
**************************************************************************************************************************************************************/
SteepDescAlgorithm::LoopState SteepDescAlgorithm::RestoreCheckpoint(SteepCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    const std::string fileName = checkpoint.file.filename().string();
    std::cout << std::format("Warm start: resuming from {} ({})", fileName, CheckpointStatusName(checkpoint.status)) << std::endl;

    // The parameters must be the same, in the same order, for the vectors to have the same meaning
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", fileName), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (checkpoint.maxIterations != m_MaxIter) {
        note(std::format("MaxIterations changed from {} to {}", checkpoint.maxIterations, m_MaxIter));
    }
    if (checkpoint.convergenceValue != m_ConvVal) {
        note(std::format("ConvergenceVal changed from {} to {}", checkpoint.convergenceValue, m_ConvVal));
    }
    if (checkpoint.numSearchPoints != m_NumSearchPoints) {
        note(std::format("NumSearchPoints changed from {} to {}", checkpoint.numSearchPoints, m_NumSearchPoints));
    }

    // The number of processes sets the number of step sizes tried, unless NumSearchPoints is set
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
    if (checkpoint.numberOfProcesses != numberOfMpiProcesses && m_NumSearchPoints <= 0) {
        note(std::format("The number of processes changed from {} to {}, which changes the step sizes tried in the line search", checkpoint.numberOfProcesses,
                         numberOfMpiProcesses));
    }

    // Report each parameter whose bounds changed
    bool boundsChanged = false;
    for (std::size_t entry = 0; entry < m_LowerBounds.size(); entry++) {
        if (checkpoint.lowerBounds[entry] != m_LowerBounds[entry] || checkpoint.upperBounds[entry] != m_UpperBounds[entry]) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.parameterNames[entry], checkpoint.lowerBounds[entry],
                             checkpoint.upperBounds[entry], m_LowerBounds[entry], m_UpperBounds[entry]));
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the analysis
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool finished = checkpoint.evaluated.has_value();             // true if the iteration of the checkpoint was finished
    m_Iteration = checkpoint.iteration;
    SetCurrentState(finished ? *checkpoint.evaluated : checkpoint.state);

    // Remember how the analysis resumed. A complete analysis stays marked as complete unless its checkpoint is updated.
    m_bResumed = true;
    m_ResumedIteration = checkpoint.iteration;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == SteepCheckpointStatus::Complete);

    // Apply changed bounds. The relative reductions were found with the old bounds, so convergence is judged again.
    bool moved = false;                                                 // true if the best solution was moved
    if (boundsChanged) {
        m_dObjFuncHistory.clear();
        for (std::size_t entry = 0; entry < m_BestAlternative.size(); entry++) {
            const double inside = std::clamp(m_BestAlternative[entry], m_LowerBounds[entry], m_UpperBounds[entry]);
            moved = moved || inside != m_BestAlternative[entry];
            m_BestAlternative[entry] = inside;
        }
    }
    if (moved) {
        note("The best solution was outside the new bounds. It was moved inside them and will be solved again");
    }

    // Set the best solution into the parameter group, which is used when the analysis is reported
    for (std::size_t entry = 0; entry < m_BestAlternative.size(); entry++) {
        m_pParamGroup->GetParamPtr(static_cast<int>(entry))->SetEstimatedValueTransformed(m_BestAlternative[entry]);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Next step of the solution loop
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    LoopState state;
    const bool initialSolve = m_Iteration == 0 && !finished;            // true if the initial values still have to be solved
    state.solveBasePoint = moved || initialSolve;

    if (finished) {
        // Continue with the next iteration, using the same test as the solution loop. Iteration zero is always followed by an iteration, and changed bounds
        // allow the search to continue from a point where it had stopped.
        if (m_Iteration > 0) {
            state.continueIterations = boundsChanged ? m_Iteration < m_MaxIter : KeepIterating(checkpoint.jacobian->derivatives);
        }

    } else if (m_Iteration > 0 && boundsChanged) {
        // The samples no longer match the bounds, so start the iteration again. The solution loop counts the iteration as it starts.
        note(std::format("Iteration {} was started again for the new bounds", m_Iteration));
        m_Iteration--;

    } else if (m_Iteration > 0) {
        // Finish the interrupted iteration, using the gradient if it was already calculated
        const JacobianRecord& record = checkpoint.jacobian ? *checkpoint.jacobian : *checkpoint.samples;
        state.startIteration = false;
        state.solveGradient = !checkpoint.jacobian;
        state.samples = JacobianSampleLocations(record);
        state.lockedParameters = record.locked;

        // Both are empty if the gradient has not been calculated
        state.gradient = record.derivatives;
        state.restoredRounds = std::move(checkpoint.lineSearch);
    }

    // Record the solve of the best solution if it finishes iteration zero, or if no further iteration will record it
    state.recordBasePoint = initialSolve || (moved && !state.continueIterations);
    return state;
}/* end RestoreCheckpoint() */

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a Steepest Descent analysis are in the working directory.
**************************************************************************************************************************************************************/
bool SteepDescAlgorithm::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstSteepIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string SteepDescAlgorithm::CheckpointFilePattern(void) {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CurrentState()

Collects the lasting state of the analysis, which is carried from one iteration to the next.
**************************************************************************************************************************************************************/
SteepState SteepDescAlgorithm::CurrentState(void) {
    return { m_BestObjective, m_BestAlternative, m_CurStepScale, m_dObjFuncHistory, m_NumUprViols, m_NumLwrViols };
}

/**************************************************************************************************************************************************************
SetCurrentState()

Sets the lasting state of the analysis from a checkpoint.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::SetCurrentState(const SteepState& state) {

    // Best solution
    m_BestObjective = state.bestObjective;
    m_BestAlternative = state.bestAlternative;

    // Progress of the search
    m_CurStepScale = state.stepScale;
    m_dObjFuncHistory = state.objectiveChanges;

    // Counters reported in the ending metrics
    m_NumUprViols = state.upperViolations;
    m_NumLwrViols = state.lowerViolations;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of the current iteration, before its first model solve. The file holds the settings and the parameters with their bounds, used to
reconcile changes to the input file when warm starting, the state carried into the iteration, and the gradient samples (except in iteration zero).

The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous iteration is used instead.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::WriteCheckpointPending(const LoopState& state) {

    // Number of MPI processes, which can set the number of step sizes tried in the line search
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Identify the file format and the iteration
    std::ostringstream text;
    text << std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    text << std::format("Iteration {}\n", m_Iteration);
    text << "BeginPending\n";

    // Settings of the analysis, using the keywords of the input file where there is one
    text << std::format("MaxIterations {}\n", m_MaxIter);
    text << std::format("ConvergenceVal {}\n", m_ConvVal);
    text << std::format("NumSearchPoints {}\n", m_NumSearchPoints);
    text << std::format("NumberOfProcesses {}\n", numberOfMpiProcesses);

    // Parameters and their bounds, in the transformed space used by the search
    const std::vector<std::string> names = ParameterNames();
    text << "Parameters";
    for (const std::string& name : names) { text << ' ' << name; }
    text << '\n';
    text << FormatValues("LowerBounds", m_LowerBounds);
    text << FormatValues("UpperBounds", m_UpperBounds);

    // State carried into the iteration
    text << FormatState(CurrentState());

    // Gradient samples. Iteration zero only solves the best alternative.
    if (m_Iteration > 0) {
        WriteJacobianSection(text, MakeJacobianRecord(names, m_BestAlternative, m_BestObjective, m_StepSize, m_DerivativeType, state.samples,
                                                      state.lockedParameters), "Samples");
    }

    // Close the section, which marks the file as complete enough to resume from
    text << "EndPending\n";

    // Create the file. A file already present is from an earlier attempt at this iteration of the same analysis, since a new analysis does not start while
    // checkpoint files from a previous analysis are present.
    std::ofstream file(CheckpointPath(m_Iteration), std::ios::out | std::ios::trunc);
    file << text.str();
    file.close();

    // A checkpoint is not required to continue the analysis, so log a problem and carry on
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to write the Steepest Descent checkpoint {}", CheckpointPath(m_Iteration).string()).c_str());
    }

    // A new iteration has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file of the current iteration. The section starts on a new line, in case an interrupted update left a partial line at the
end of the file. A checkpoint is not required to continue the analysis, so a failure is logged and the analysis carries on.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before the next model solve
    std::ofstream file(CheckpointPath(m_Iteration), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the Steepest Descent checkpoint {}", CheckpointPath(m_Iteration).string()).c_str());
    }
}

/**************************************************************************************************************************************************************
WriteCheckpointJacobian()

Appends the gradient of the current iteration, once its samples are solved. The locked flags are those after CalculateJacobian2().
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::WriteCheckpointJacobian(const LoopState& state, const std::vector<double>& objectives) {

    std::ostringstream text;
    WriteJacobianSection(text, MakeJacobianRecord(ParameterNames(), m_BestAlternative, m_BestObjective, m_StepSize, m_DerivativeType, state.samples,
                                                  state.lockedParameters, objectives, state.gradient), "Jacobian");
    AppendToCheckpoint(text.str());
}

/**************************************************************************************************************************************************************
WriteCheckpointLineSearch()

Appends the step sizes tried in a round of the line search and their objectives, once the round is solved.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::WriteCheckpointLineSearch(int round, const SteepLineSearchRound& lineSearch) {

    // Rounds are numbered from zero, in the order they are solved
    std::string text = std::format("BeginLineSearch {}\n", round);
    text += FormatValues("StepSizes", lineSearch.multipliers);
    text += FormatValues("Objectives", lineSearch.objectives);
    text += "EndLineSearch\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the result of the current iteration, once it is recorded. This is the state carried into the next iteration.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::WriteCheckpointEvaluated(void) {

    AppendToCheckpoint("BeginEvaluated\n" + FormatState(CurrentState()) + "EndEvaluated\n");

    // A completion marker has to follow this section to count
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the file of the final iteration, once the solution loop has ended.
**************************************************************************************************************************************************************/
void SteepDescAlgorithm::WriteCheckpointComplete(void) {
    AppendToCheckpoint("Complete\n");
    m_bCheckpointComplete = true;
}

/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, or its pending section is incomplete or malformed.

Later sections are only used if they are complete and valid, so a file that was interrupted while one was being written is read at the status of the section
before it. If a section was written again after such an interruption, the last complete one is used.
**************************************************************************************************************************************************************/
std::optional<SteepCheckpoint> SteepDescAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file. The samples are within the pending section.
    enum class Section { None, Pending, Samples, Jacobian, LineSearch, Evaluated };

    // The checkpoint being read, which remembers where it came from
    SteepCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    bool pendingComplete = false;                                       // true once the pending section has been closed
    bool valid = true;                                                  // false if any line of the current section was malformed
    bool complete = false;                                              // true if the completion marker follows the last evaluated section

    // Values of the section being read, kept until the section is known to be complete
    std::vector<std::string> block;                                     // Lines of a samples or Jacobian section
    std::optional<int> round;                                           // Number of a line search round
    SteepLineSearchRound lineSearch;                                    // Values of a line search round
    SteepState evaluated;                                               // Values of an evaluated section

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

        // File identification. An unreadable version or iteration is rejected below.
        if (key == kCheckpointHeader) {
            checkpoint.version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);
        } else if (key == "Iteration" && section == Section::None) {
            checkpoint.iteration = values.empty() ? -1 : ParseInt(values[0]).value_or(-1);

        // Pending section. The file cannot be used if any line in it is malformed.
        } else if (key == "BeginPending" && !pendingComplete) {
            section = Section::Pending;
        } else if (key == "EndPending" && section == Section::Pending) {
            if (!valid) { return std::nullopt; }
            pendingComplete = true;
            section = Section::None;

        // Samples, within the pending section
        } else if (key == "BeginSamples" && section == Section::Pending) {
            block.clear();
            section = Section::Samples;
        } else if (key == "EndSamples" && section == Section::Samples) {
            checkpoint.samples = ReadJacobianSection(block);
            valid = valid && checkpoint.samples && !checkpoint.samples->IsEvaluated();
            section = Section::Pending;

        // Jacobian section, which replaces an earlier one and the results that followed it
        } else if (key == "BeginJacobian" && pendingComplete) {
            block.clear();
            section = Section::Jacobian;
        } else if (key == "EndJacobian" && section == Section::Jacobian) {
            std::optional<JacobianRecord> jacobian = ReadJacobianSection(block);
            if (jacobian && jacobian->IsEvaluated()) {
                checkpoint.jacobian = std::move(jacobian);
                checkpoint.lineSearch.clear();
                checkpoint.evaluated.reset();
                complete = false;
            }
            section = Section::None;

        // Line search section. A round replaces an earlier one with the same number, and those after it.
        } else if (key == "BeginLineSearch" && checkpoint.jacobian) {
            round = values.empty() ? std::nullopt : ParseInt(values[0]);
            lineSearch = SteepLineSearchRound{};
            valid = true;
            section = Section::LineSearch;
        } else if (key == "EndLineSearch" && section == Section::LineSearch) {
            const bool consistent = !lineSearch.multipliers.empty() && lineSearch.multipliers.size() == lineSearch.objectives.size();
            if (valid && consistent && round && *round >= 0 && *round <= std::ssize(checkpoint.lineSearch)) {
                checkpoint.lineSearch.resize(*round);
                checkpoint.lineSearch.push_back(std::move(lineSearch));
            }
            section = Section::None;

        // Evaluated section, which must be followed by the completion marker for that to count
        } else if (key == "BeginEvaluated" && pendingComplete) {
            evaluated = SteepState{};
            valid = true;
            section = Section::Evaluated;
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            if (valid && evaluated.bestAlternative.size() == checkpoint.parameterNames.size()) {
                checkpoint.evaluated = std::move(evaluated);
            }
            complete = false;
            section = Section::None;
        } else if (key == "Complete" && section == Section::None) {
            complete = checkpoint.evaluated.has_value();

        // Values within a section
        } else if (section == Section::Pending) {
            valid = valid && ReadPendingValue(key, values, checkpoint);
        } else if (section == Section::Evaluated) {
            valid = valid && ReadStateValue(key, values, evaluated);
        } else if (section == Section::LineSearch) {
            // Both lines hold one value per step size
            std::optional<std::vector<double>> list = ParseDoubles(values);
            valid = valid && list && (key == "StepSizes" || key == "Objectives");
            if (valid) { ((key == "StepSizes") ? lineSearch.multipliers : lineSearch.objectives) = std::move(*list); }
        }

        // Any other line was left by an interrupted update and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || checkpoint.iteration < 0 || !pendingComplete) { return std::nullopt; }

    // Every vector must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.lowerBounds.size() != numberOfParameters || checkpoint.upperBounds.size() != numberOfParameters ||
        checkpoint.state.bestAlternative.size() != numberOfParameters) {
        return std::nullopt;
    }

    // Every iteration after iteration zero needs its samples, and needs its gradient before it can be finished
    const auto matchesParameters = [&](const std::optional<JacobianRecord>& record) {
        return !record || record->parameterNames == checkpoint.parameterNames;
    };
    if (!matchesParameters(checkpoint.samples) || !matchesParameters(checkpoint.jacobian)) { return std::nullopt; }
    if (checkpoint.iteration > 0 && (!checkpoint.samples || (checkpoint.evaluated && !checkpoint.jacobian))) { return std::nullopt; }

    // Status of the file, given by its last complete section
    if (complete) { checkpoint.status = SteepCheckpointStatus::Complete; }
    else if (checkpoint.evaluated) { checkpoint.status = SteepCheckpointStatus::Evaluated; }
    else if (checkpoint.jacobian) { checkpoint.status = SteepCheckpointStatus::Jacobian; }

    // Return the checkpoint to the calling function
    return checkpoint;
}/* end ReadCheckpointFile() */

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the most recent usable checkpoint. If the file of the most recent iteration is incomplete or unreadable, for example because the analysis was interrupted
while it was being written, the previous iteration is used instead. Returns nothing if no file can be used.
**************************************************************************************************************************************************************/
std::optional<SteepCheckpoint> SteepDescAlgorithm::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::sort(files.rbegin(), files.rend());

    // Use the first file that can be read and agrees with its file name
    for (const auto& [iteration, path] : files) {
        std::optional<SteepCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->iteration == iteration) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which iteration was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }
    return std::nullopt;
}

/******************************************************************************
Calibrate()

Calibrate the model using the Steepest Descent algorithm.

Note: post-hoc regression statistics (variance/covariance, via StatsClass)
have not yet been ported to work with the new Algorithm base class - the same
limitation currently applies to GeneticAlgorithm::Calibrate() and
LevenbergAlgorithm::Calibrate() on this branch. For now, Calibrate() simply
performs the optimization.
******************************************************************************/
void SteepDescAlgorithm::Calibrate(void) {
    Optimize();
}/* end Calibrate() */

/******************************************************************************
WriteStartingMetrics()

Write out algorithm setup information prior to running the analysis.
******************************************************************************/
void SteepDescAlgorithm::WriteStartingMetrics(void) {

    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    fprintf(pFile, "Algorithm         : Steepest-Descent\n");
    fprintf(pFile, "Max Iterations    : %d\n", m_MaxIter);
    fprintf(pFile, "Convergence Val   : %E\n", m_ConvVal);
    fprintf(pFile, "Search Points     : %s\n", (m_NumSearchPoints > 0) ? std::to_string(m_NumSearchPoints).c_str() : "auto (# of MPI workers)");

    // Write the parameter banner to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Convergence\n");

    fclose(pFile);
}/* end WriteStartingMetrics() */

/******************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
******************************************************************************/
void SteepDescAlgorithm::WriteEndingMetrics(void) {

    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm        : Steepest-Descent\n");
    fprintf(pFile, "Max Iterations   : %d\n", m_MaxIter);
    fprintf(pFile, "Convergence Val  : %E\n", m_ConvVal);
    fprintf(pFile, "Iterations       : %d\n", m_Iteration);
    fprintf(pFile, "Total Evals      : %d\n", m_NumSolves);
    fprintf(pFile, "Upper Violations : %d\n", m_NumUprViols);
    fprintf(pFile, "Lower Violations : %d\n", m_NumLwrViols);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the analysis resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start       : Resumed from iteration {} ({})\n", m_ResumedIteration, CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish an interrupted iteration. Solves found in the cache are not counted.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Solves: {} model solves to finish iteration {}\n", m_ResumedSolves, m_ResumedIteration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note  : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    fclose(pFile);
}/* end WriteEndingMetrics() */

/******************************************************************************
STPDSC_Program()

Create a model and solve using the steepest descent algorithm.
******************************************************************************/
void STPDSC_Program(int argc, StringType argv[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine the behavior based on rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine.
        SteepDescAlgorithm* SteepDesc = new SteepDescAlgorithm();

        // Begin the primary worker operations. This transfers information to the secondary
        // workers and manages the solution process.
        SteepDesc->Optimize();

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine.
        ModelWorker worker = ModelWorker(true);

        // Start the work on the processor.
        worker.WorkMPI();

        // Tear-down is triggered by the primary worker. Perform any additional cleanup actions.
    }

} /* end STPDSC_Program() */
