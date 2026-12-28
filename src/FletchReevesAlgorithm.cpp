/**************************************************************************************************************************************************************

The Fletcher-Reeves algorithm is a first-order optimization algorithm, which utilizes the concept of conjugate directions in conjunction with the steepest-
descent information (negative of the gradient). Each iteration performs a line search along the current conjugate direction, computes the gradient at the
new location, and updates the conjugate direction using the Polak-Ribiere formula (reverting to steepest descent if the direction is not a descent
direction). The gradient is computed by the OptMathClass2 class and the line searches are performed by the OptSearchClass2 class, with model evaluations
solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "FletchReevesAlgorithm.h"

// Include C++ classes
#include <algorithm>                                                    // std::clamp and std::sort
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <utility>                                                      // std::pair, for the numbered checkpoint files

/**************************************************************************************************************************************************************
Checkpoint constants and helpers

The analysis is checkpointed to one file per iteration, OstFletchIteration_<i>.txt. Values are written in their shortest round-trip form so that a restored
analysis is identical to the analysis that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();   // Objective of a point that has not been solved
constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstFletchIteration_";     // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichFletchCheckpoint"; // First keyword of every checkpoint file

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
std::string_view CheckpointStatusName(FletchCheckpointStatus status) {
    switch (status) {
        case FletchCheckpointStatus::Pending: return "pending";
        case FletchCheckpointStatus::Solves: return "solves";
        case FletchCheckpointStatus::Evaluated: return "evaluated";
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
JoinWords()

Returns the words of a checkpoint line as one text, separated by single spaces.
**************************************************************************************************************************************************************/
std::string JoinWords(std::span<const std::string> words) {
    std::string text;
    for (const std::string& word : words) {
        // Only words after the first need a separator
        if (!text.empty()) { text += ' '; }
        text += word;
    }
    return text;
}

/**************************************************************************************************************************************************************
FormatState()

Returns the lines that describe the state carried between iterations, for the pending and evaluated sections.
**************************************************************************************************************************************************************/
std::string FormatState(const FletchState& state) {

    // Current solution
    std::string text = std::format("Objective {}\n", state.objective);
    text += FormatValues("Point", state.point);

    // Search directions and convergence history
    text += FormatValues("DescentDirection", state.descentDirection);
    text += FormatValues("ConjugateDirection", state.conjugateDirection);
    text += FormatValues("ObjectiveChanges", state.objectiveChanges);

    // Counters of the algorithm
    text += std::format("AlgorithmEvals {}\n", state.algorithmEvaluations);
    text += std::format("Restarts {}\n", state.restarts);
    text += std::format("UpperViolations {}\n", state.upperViolations);
    text += std::format("LowerViolations {}\n", state.lowerViolations);

    // Counters of the gradient calculations and line searches
    text += std::format("GradientEvals {}\n", state.gradientCounters.gradients);
    text += std::format("DerivativeEvals {}\n", state.gradientCounters.derivatives);
    text += std::format("BoundMinEvals {}\n", state.searchCounters.bracketing);
    text += std::format("GoldenSectionEvals {}\n", state.searchCounters.goldenSection);
    text += std::format("BrentEvals {}\n", state.searchCounters.brent);
    return text;
}

/**************************************************************************************************************************************************************
ReadStateValue()

Reads a line written by FormatState(). Returns false if the keyword is not part of the state or its value is malformed.
**************************************************************************************************************************************************************/
bool ReadStateValue(const std::string& key, std::span<const std::string> values, FletchState& state) {

    // Lines holding a list of values
    std::vector<double>* list = nullptr;
    if (key == "Point") { list = &state.point; }
    else if (key == "DescentDirection") { list = &state.descentDirection; }
    else if (key == "ConjugateDirection") { list = &state.conjugateDirection; }
    else if (key == "ObjectiveChanges") { list = &state.objectiveChanges; }

    // Store the list. Some lists can be empty; the sizes are checked once the section is complete.
    if (list) {
        std::optional<std::vector<double>> numbers = ParseDoubles(values);
        if (numbers) { *list = std::move(*numbers); }
        return numbers.has_value();
    }

    // The objective is the only other line that is not a counter
    if (values.size() != 1) { return false; }
    if (key == "Objective") {
        const std::optional<double> objective = ParseDouble(values[0]);
        state.objective = objective.value_or(kInfinity);
        return objective.has_value();
    }

    // Counters of the algorithm
    int* counter = nullptr;
    if (key == "AlgorithmEvals") { counter = &state.algorithmEvaluations; }
    else if (key == "Restarts") { counter = &state.restarts; }
    else if (key == "UpperViolations") { counter = &state.upperViolations; }
    else if (key == "LowerViolations") { counter = &state.lowerViolations; }

    // Counters of the gradient calculations and line searches
    else if (key == "GradientEvals") { counter = &state.gradientCounters.gradients; }
    else if (key == "DerivativeEvals") { counter = &state.gradientCounters.derivatives; }
    else if (key == "BoundMinEvals") { counter = &state.searchCounters.bracketing; }
    else if (key == "GoldenSectionEvals") { counter = &state.searchCounters.goldenSection; }
    else if (key == "BrentEvals") { counter = &state.searchCounters.brent; }

    // Store the counter. An unknown keyword has nowhere to be stored.
    const std::optional<int> count = ParseInt(values[0]);
    if (!counter || !count) { return false; }
    *counter = *count;
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a settings, parameter or state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, FletchCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return !values.empty();
    }

    // Descriptions of the finite difference and line search settings are only compared, so they are also kept as text
    if (key == "FiniteDifferences" || key == "LineSearch") {
        ((key == "FiniteDifferences") ? checkpoint.finiteDifferences : checkpoint.lineSearch) = JoinWords(values);
        return !values.empty();
    }

    // Bounds hold one value per parameter
    if (key == "LowerBounds" || key == "UpperBounds") {
        std::optional<std::vector<double>> bounds = ParseDoubles(values);
        if (!bounds) { return false; }
        ((key == "LowerBounds") ? checkpoint.lowerBounds : checkpoint.upperBounds) = std::move(*bounds);
        return true;
    }

    // Settings of the algorithm, which hold a single number
    const std::optional<double> value = (values.size() == 1) ? ParseDouble(values[0]) : std::nullopt;
    if (key == "MaxIterations") { checkpoint.maxIterations = static_cast<int>(value.value_or(0)); }
    else if (key == "ConvergenceVal") { checkpoint.convergenceValue = value.value_or(0); }
    else if (key == "MaxStalls") { checkpoint.maxStalls = static_cast<int>(value.value_or(0)); }

    // Any other line has to be part of the state carried into the iteration
    else { return ReadStateValue(key, values, checkpoint.state); }
    return value.has_value();
}

/**************************************************************************************************************************************************************
ReadSample()

Reads a line of a solves section, which holds the objective of a parameter set followed by its values, into the batch. Returns false if it is malformed. A
line without parameter values is a parameter set that was not solved.
**************************************************************************************************************************************************************/
bool ReadSample(const std::string& key, std::span<const std::string> values, std::size_t numberOfParameters, FletchSolves& solves) {

    // The line holds the objective, and then either every parameter value or none
    const std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (key != "Sample" || !numbers || (numbers->size() != 1 && numbers->size() != numberOfParameters + 1)) {
        return false;
    }

    // Split the objective from the parameter values
    solves.objectives.push_back(numbers->front());
    solves.samples.emplace_back(numbers->begin() + 1, numbers->end());
    return true;
}

/**************************************************************************************************************************************************************
StateIsComplete()

Returns true if the vectors of a state have the right size. The search directions may both be missing, if they still have to be calculated.
**************************************************************************************************************************************************************/
bool StateIsComplete(const FletchState& state, std::size_t numberOfParameters) {
    const std::size_t directionSize = state.conjugateDirection.size();
    return state.point.size() == numberOfParameters && state.descentDirection.size() == directionSize &&
           (directionSize == 0 || directionSize == numberOfParameters);
}

/**************************************************************************************************************************************************************
LargestMagnitude()

Returns the largest magnitude of the components of a search direction, which is zero if the gradient vanished.
**************************************************************************************************************************************************************/
double LargestMagnitude(const std::vector<double>& direction) {
    double largest = 0.00;
    for (double component : direction) { largest = MyMax(largest, fabs(component)); }
    return largest;
}

} // namespace

/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. All parameters are assigned default values and then the user input file is checked for overriding values.
**************************************************************************************************************************************************************/
FletchReevesAlgorithm::FletchReevesAlgorithm() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    // Read Fletcher-Reeves information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile != NULL) {
        // Identify the Fletcher-Reeves block within the file
        if (CheckToken(pFile, "BeginFletchReevesAlg", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndFletchReevesAlg", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginFletchReevesAlg", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndFletchReevesAlg") == NULL) {

                if (strstr(line, "ConvergenceVal") != NULL) {
                    // Set the convergence value
                    sscanf(line, "%s %lf", tmp, &m_ConvVal);
                }
                else if (strstr(line, "MaxStalls") != NULL) {
                    // Set the number of converged iterations required to stop
                    sscanf(line, "%s %d", tmp, &m_MaxCount);
                }
                else if (strstr(line, "MaxIterations") != NULL) {
                    // Set the maximum number of iterations
                    sscanf(line, "%s %d", tmp, &m_MaxIter);
                }

                // Get the next line
                line = GetNxtDataLine(pFile, inputFilename);
            }
        }
        else {
            // The Fletcher-Reeves algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    }

    // Initialize the gradient and line search classes. Both solve their parameter sets through this algorithm.
    m_NumParams = m_pParamGroup->GetNumParams();
    m_pMath = new OptMathClass2(m_pParamGroup, [this](std::vector<std::vector<double>> samples) { return Evaluate(samples); });
    m_pSearch = new OptSearchClass2(m_pParamGroup, [this](std::vector<std::vector<double>> samples) { return Evaluate(samples); });

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the algorithm and it's member variables
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::Destroy(void) {

    delete m_pMath;
    m_pMath = NULL;
    delete m_pSearch;
    m_pSearch = NULL;

    IncDtorCount();
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets a parameter set into the parameter group so that it is reflected in the log/model state.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::SetParameterGroup(std::vector<double> parameters) {

    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
Evaluate()

Solves a set of parameter sets and returns their objectives. The best solution of the analysis is updated so that the base class can preserve the best model.
Empty parameter sets are not solved and are returned with an infinite objective.

Every model solve of the analysis is made here, one batch at a time. Each batch is checkpointed once it is solved. When a warm start repeats an interrupted
iteration, batches that were already solved are taken from the checkpoint, as long as the search still asks for the same parameter sets.
**************************************************************************************************************************************************************/
std::vector<double> FletchReevesAlgorithm::Evaluate(std::vector<std::vector<double>> samples) {

    std::vector<double> objectives(samples.size(), INFINITY);

    // Position of this batch within the current iteration
    const int batch = m_NumBatches;
    m_NumBatches++;

    if (batch < std::ssize(m_RestoredSolves) && m_RestoredSolves[batch].samples == samples) {
        // The batch was solved before the interruption
        objectives = m_RestoredSolves[batch].objectives;
    }
    else {
        // The search has gone past the restored batches, or a changed setting made it ask for other parameter sets. Later batches no longer apply.
        m_RestoredSolves.clear();

        // Solve the batch, then checkpoint it
        ManageSingleObjectiveIterations(samples, 0, m_NumParams, objectives);
        WriteCheckpointSolves(batch, { samples, objectives });
    }

    // Track the best solution
    for (int entrySample = 0; entrySample < (int)samples.size(); entrySample++) {
        if (!samples[entrySample].empty() && (objectives[entrySample] < m_BestObjective)) {
            m_BestObjective = objectives[entrySample];
            m_BestAlternative = samples[entrySample];
        }
    }

    return objectives;
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using the Fletcher-Reeves algorithm.

The analysis is checkpointed every iteration. When warm starting, the previous model solves are loaded into the cache and the analysis resumes from the most
recent checkpoint. The cache is only checked if caching is enabled in the input file; otherwise model solves that were interrupted are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<FletchCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable Fletcher-Reeves checkpoint ({}) was found in {}. Warm start requires a previous "
                                      "analysis run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();
        m_SolvesAtResume = m_NumSolves;
    }
    else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous Fletcher-Reeves analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Get the upper and lower bounds
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        m_UpperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
        m_LowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
    }

    // Working values of the solution loop, from a new analysis or restored from the checkpoint
    LoopState state = m_bWarmStart ? RestoreCheckpoint(std::move(*checkpoint)) : StartAnalysis();

    // A warm start moved the solution of a finished analysis inside new bounds, and no iterations are left. Replace its result.
    if (state.solveMovedPoint) {
        SolvePoint();
        RecordIteration(0.00);
        WriteCheckpointEvaluated();
    }

    // Main loop. A finished analysis that was resumed without more iterations goes straight past it.
    while (state.continueIterations) {

        // Start the next iteration, unless an interrupted one is being finished
        if (state.startIteration) {
            m_CurIter++;
            WriteCheckpointPending();
        }

        // Start the search directions, in iteration zero or after a warm start with new bounds. This solves the current point if needed.
        if (m_ConjugateDirection.empty()) {
            InitializeDirections();
        }

        // Every iteration after iteration zero searches along the current direction, then updates it. There is nothing to search if the gradient vanished.
        if (m_CurIter > 0) {
            const double startObjective = m_Objective;
            if (LargestMagnitude(m_ConjugateDirection) > 0.00) {
                SearchLine();
                UpdateDirections();
            }

            // Track the changes in the objective that are used to check convergence. Only the last MaxStalls changes are needed.
            const double objectiveChange = fabs(startObjective - m_Objective);
            m_ObjectiveChanges.push_back(objectiveChange);
            if (std::ssize(m_ObjectiveChanges) > MyMax(m_MaxCount, 1)) {
                m_ObjectiveChanges.erase(m_ObjectiveChanges.begin());
            }

            // Write the iteration result to the log file
            RecordIteration(objectiveChange);
        }

        // Checkpoint the result of the iteration
        WriteCheckpointEvaluated();

        // Count the model solves needed to finish the interrupted iteration, for the ending metrics
        if (m_bResumed && m_CurIter == m_ResumedIteration && m_ResumedStatus < FletchCheckpointStatus::Evaluated) {
            m_ResumedSolves = m_NumSolves - m_SolvesAtResume;
        }

        // Continue with a new iteration, unless the analysis is finished
        m_RestoredSolves.clear();
        m_bCheckRecord = false;
        state.startIteration = true;
        state.continueIterations = KeepIterating();
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Report the final solution as the optimal. Moves that tie the current objective are accepted by the algorithm, so the final solution can differ from
    // the first parameter set found with the same objective.
    if (m_Objective <= m_BestObjective) {
        m_BestObjective = m_Objective;
        m_BestAlternative = m_Point;
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();
}

/**************************************************************************************************************************************************************
SolvePoint()

Solves the current point, which starts the search or follows a point that was moved by a warm start.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::SolvePoint(void) {
    m_Objective = Evaluate({ m_Point })[0];
    m_AlgCount++;
}

/**************************************************************************************************************************************************************
CalculateGradient()

Calculates the gradient at the current point. If one of the perturbed parameter sets has a lower objective, it becomes the current point. The gradient that is
returned remains the one at the original point.
**************************************************************************************************************************************************************/
std::vector<double> FletchReevesAlgorithm::CalculateGradient(void) {

    // Lowest objective found by the gradient calculations, starting from the current point
    double lowestObjective = m_Objective;
    std::vector<double> lowestPoint = m_Point;
    const std::vector<double> gradient = m_pMath->CalcGradient(m_Point, m_Objective, lowestObjective, lowestPoint);

    // Move to a better minimum, if one was found
    if (lowestObjective < m_Objective) {
        m_Point = lowestPoint;
        m_Objective = lowestObjective;
    }
    return gradient;
}

/**************************************************************************************************************************************************************
InitializeDirections()

Starts the search directions from the negative of the gradient at the current point (steepest descent). The current point is solved first if its objective is not
known, which is the case for the initial parameter values and for a point that a warm start moved inside new bounds.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::InitializeDirections(void) {

    // Solve the current point
    if (m_Objective == kInfinity) {
        SolvePoint();
    }

    // Iteration zero reports the initial parameter values, before the gradient calculations can move the search to a better point
    if (m_CurIter == 0) {
        RecordIteration(m_Objective);
    }

    // Both directions start as the negative of the gradient
    m_DescentDirection = CalculateGradient();
    for (double& component : m_DescentDirection) { component = -component; }
    m_ConjugateDirection = m_DescentDirection;
}

/**************************************************************************************************************************************************************
SearchLine()

Moves the current point to the minimum along the conjugate direction. The point does not move if no better parameter set is found.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::SearchLine(void) {

    // Normalize the search direction so that the largest value is 1.00
    std::vector<double> direction = m_ConjugateDirection;
    const double largest = LargestMagnitude(direction);
    for (double& component : direction) { component /= largest; }

    // Line minimization, which also tracks the lowest objective it finds
    double lowestObjective = m_Objective;
    std::vector<double> lowestPoint = m_Point;
    const double stepSize = m_pSearch->CalcStepSize(m_Point, m_Objective, direction, lowestObjective, lowestPoint);

    // Apply the step
    std::vector<double> newPoint = m_Point;
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        const double oldValue = m_Point[entryParameter];
        const double step = direction[entryParameter] * stepSize;
        newPoint[entryParameter] += step;

        // If it's out of bounds, move half the distance to upr/lwr
        if (newPoint[entryParameter] > m_UpperBounds[entryParameter]) {
            newPoint[entryParameter] = (m_UpperBounds[entryParameter] + oldValue) / 2.00;
            m_NumUprViols++;
        }
        if (newPoint[entryParameter] < m_LowerBounds[entryParameter]) {
            newPoint[entryParameter] = (oldValue + m_LowerBounds[entryParameter]) / 2.00;
            m_NumLwrViols++;
        }
    }

    // Solve the new point, and move to it unless the objective is worse
    const double newObjective = Evaluate({ newPoint })[0];
    m_AlgCount++;
    if (newObjective <= m_Objective) {
        m_Point = newPoint;
        m_Objective = newObjective;
    }

    // Use the lowest point of the line search if it is better still
    if (lowestObjective < m_Objective) {
        m_Point = lowestPoint;
        m_Objective = lowestObjective;
    }
}

/**************************************************************************************************************************************************************
UpdateDirections()

Updates the search directions with the gradient at the new location, using the Polak-Ribiere formula. The conjugate direction is set to zero if the gradient
vanished, which ends the analysis.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::UpdateDirections(void) {

    // Compute the gradient at the new location
    const std::vector<double> gradient = CalculateGradient();

    // If the gradient vanished, the solution is at a stationary point and the search is complete. This is not counted as a steepest-descent restart.
    bool bZeroGradient = true;
    for (double component : gradient) {
        if (component != 0.00) { bZeroGradient = false; }
    }

    // Compare the new gradient with the previous one
    double gg = 0.00;
    double dgg = 0.00;
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        gg += m_DescentDirection[entryParameter] * m_DescentDirection[entryParameter];
        dgg += (gradient[entryParameter] + m_DescentDirection[entryParameter]) * gradient[entryParameter];
    }

    // The search is also complete if the previous gradient is too small to compare with
    if (bZeroGradient || gg == 0.00) {
        m_ConjugateDirection.assign(m_NumParams, 0.00);
        return;
    }

    // Update the conjugate direction (Polak-Ribiere)
    const double gam = dgg / gg;
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        m_DescentDirection[entryParameter] = -gradient[entryParameter];
        m_ConjugateDirection[entryParameter] = m_DescentDirection[entryParameter] + gam * m_ConjugateDirection[entryParameter];
    }

    // Check the slope, using steepest descent if the direction is not a descent direction
    const double slope = DotProduct(m_ConjugateDirection.data(), gradient.data(), m_NumParams);
    if (slope >= 0.00) {
        m_ConjugateDirection = m_DescentDirection;
        m_NumRestarts++;
    }
}

/**************************************************************************************************************************************************************
KeepIterating()

Returns true if the analysis should continue after the current iteration, under the current settings. It ends once the change in the objective was within the
convergence value for MaxStalls successive iterations, the maximum number of iterations is reached, or the gradient vanished.
**************************************************************************************************************************************************************/
bool FletchReevesAlgorithm::KeepIterating(void) {

    // Count the most recent successive iterations that were within the convergence value
    int stalls = 0;
    for (auto change = m_ObjectiveChanges.rbegin(); change != m_ObjectiveChanges.rend() && *change <= m_ConvVal; ++change) {
        stalls++;
    }
    const bool converged = stalls > 0 && stalls >= m_MaxCount;

    // Directions that still have to be calculated do not mean that the gradient vanished
    const bool vanished = !m_ConjugateDirection.empty() && LargestMagnitude(m_ConjugateDirection) <= 0.00;

    return !converged && !vanished && m_CurIter < m_MaxIter;
}

/**************************************************************************************************************************************************************
RecordIteration()

Sets the current point into the parameter group and writes the current iteration to the output file. The iteration being finished by a warm start is not written
again if it was already recorded before the interruption.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::RecordIteration(double objectiveChange) {

    SetParameterGroup(m_Point);
    if (!m_bCheckRecord || !IsIterationRecorded(m_CurIter)) {
        WriteRecord2(m_CurIter, m_Objective, objectiveChange, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new analysis from the initial parameter values, and returns the working values of the solution loop. The loop starts with iteration zero, which solves
the initial values and calculates the first search direction.
**************************************************************************************************************************************************************/
FletchReevesAlgorithm::LoopState FletchReevesAlgorithm::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("FletchReevesAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_NumParams, m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Start from the initial parameter values. Their objective and the search directions are not known yet.
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        m_Point.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetInitialValueTransformed());
    }

    // The solution loop counts the iteration as it starts, so start before iteration zero
    m_CurIter = -1;
    return LoopState{};
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the analysis from the most recent checkpoint, and returns the working values of the solution loop. The analysis resumes from the last complete section:
- Pending or Solves: the iteration is repeated from its start, without solving the batches of model solves in the checkpoint again.
- Evaluated:         the next iteration is started, if the analysis continues under the current settings.
- Complete:          as for Evaluated. No model solves are made unless the settings or the bounds changed so that the analysis continues.

The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are reconciled and reported:
- Settings take their values from the current input file.
- If the bounds changed, an unfinished iteration is started again, and an analysis that had converged continues, because convergence was judged with the old
  bounds. A point outside the new bounds is moved inside them and solved again. The search directions are calculated again from the gradient.
**************************************************************************************************************************************************************/
FletchReevesAlgorithm::LoopState FletchReevesAlgorithm::RestoreCheckpoint(FletchCheckpoint checkpoint) {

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
    if (checkpoint.maxStalls != m_MaxCount) {
        note(std::format("MaxStalls changed from {} to {}", checkpoint.maxStalls, m_MaxCount));
    }

    // Settings of the gradient calculations and line searches
    if (checkpoint.finiteDifferences != m_pMath->DescribeSettings()) {
        note(std::format("The finite differences changed from [{}] to [{}]", checkpoint.finiteDifferences, m_pMath->DescribeSettings()));
    }
    if (checkpoint.lineSearch != m_pSearch->DescribeSettings()) {
        note(std::format("The line search changed from [{}] to [{}]", checkpoint.lineSearch, m_pSearch->DescribeSettings()));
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
    m_CurIter = checkpoint.iteration;
    SetCurrentState(finished ? *checkpoint.evaluated : checkpoint.state);

    // Remember how the analysis resumed. A complete analysis stays marked as complete unless its checkpoint is updated.
    m_bResumed = true;
    m_ResumedIteration = checkpoint.iteration;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == FletchCheckpointStatus::Complete);

    // Apply changed bounds. Convergence is judged again, and the search directions are calculated again.
    bool moved = false;                                                 // true if the current point was moved
    if (boundsChanged) {
        m_ObjectiveChanges.clear();
        m_DescentDirection.clear();
        m_ConjugateDirection.clear();

        // Move the current point inside the bounds
        for (std::size_t entry = 0; entry < m_Point.size(); entry++) {
            const double inside = std::clamp(m_Point[entry], m_LowerBounds[entry], m_UpperBounds[entry]);
            moved = moved || inside != m_Point[entry];
            m_Point[entry] = inside;
        }
    }
    if (moved) {
        m_Objective = kInfinity;                                        // An infinite objective marks the point as not solved
        note("The current solution was outside the new bounds. It was moved inside them and will be solved again");
    }

    // The current point has the best objective found so far, because the search always moves to a better point
    m_BestObjective = m_Objective;
    m_BestAlternative = m_Point;

    // An interrupted iteration may already be recorded, but only if a batch of it was solved. Without one, any record is from before the iteration was
    // started again. It has to be recorded again if its result will be replaced, which for iteration zero is only the case if the initial values were moved.
    m_bCheckRecord = !finished && !moved && !checkpoint.solves.empty() && (!boundsChanged || m_CurIter == 0);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Next step of the solution loop
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    LoopState state;
    if (finished) {
        // Continue with the next iteration, using the same test as the solution loop. If none is left, a moved point still has to be solved.
        state.continueIterations = KeepIterating();
        state.solveMovedPoint = moved && !state.continueIterations;
    }
    else if (boundsChanged) {
        // The solves no longer match the bounds, so start the iteration again. The solution loop counts the iteration as it starts.
        note(std::format("Iteration {} was started again for the new bounds", m_CurIter));
        m_CurIter--;
    }
    else {
        // Finish the interrupted iteration, reusing the batches that were already solved
        state.startIteration = false;
        m_RestoredSolves = std::move(checkpoint.solves);
    }
    return state;
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a Fletcher-Reeves analysis are in the working directory.
**************************************************************************************************************************************************************/
bool FletchReevesAlgorithm::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstFletchIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string FletchReevesAlgorithm::CheckpointFilePattern(void) {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CurrentState()

Collects the lasting state of the analysis, which is carried from one iteration to the next.
**************************************************************************************************************************************************************/
FletchState FletchReevesAlgorithm::CurrentState(void) {

    // Current solution, search directions and convergence history
    FletchState state;
    state.objective = m_Objective;
    state.point = m_Point;
    state.descentDirection = m_DescentDirection;
    state.conjugateDirection = m_ConjugateDirection;
    state.objectiveChanges = m_ObjectiveChanges;

    // Counters reported in the ending metrics
    state.algorithmEvaluations = m_AlgCount;
    state.restarts = m_NumRestarts;
    state.upperViolations = m_NumUprViols;
    state.lowerViolations = m_NumLwrViols;
    state.gradientCounters = m_pMath->GetCounters();
    state.searchCounters = m_pSearch->GetCounters();
    return state;
}

/**************************************************************************************************************************************************************
SetCurrentState()

Sets the lasting state of the analysis from a checkpoint.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::SetCurrentState(const FletchState& state) {

    // Current solution, search directions and convergence history
    m_Objective = state.objective;
    m_Point = state.point;
    m_DescentDirection = state.descentDirection;
    m_ConjugateDirection = state.conjugateDirection;
    m_ObjectiveChanges = state.objectiveChanges;

    // Counters reported in the ending metrics
    m_AlgCount = state.algorithmEvaluations;
    m_NumRestarts = state.restarts;
    m_NumUprViols = state.upperViolations;
    m_NumLwrViols = state.lowerViolations;
    m_pMath->SetCounters(state.gradientCounters);
    m_pSearch->SetCounters(state.searchCounters);
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of the current iteration, before its first model solve. The file holds the settings and the parameters with their bounds, used to
reconcile changes to the input file when warm starting, and the state carried into the iteration.

The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous iteration is used instead.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::WriteCheckpointPending(void) {

    // Identify the file format and the iteration
    std::string text = std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    text += std::format("Iteration {}\n", m_CurIter);
    text += "BeginPending\n";

    // Settings of the analysis, using the keywords of the input file where there is one
    text += std::format("MaxIterations {}\n", m_MaxIter);
    text += std::format("ConvergenceVal {}\n", m_ConvVal);
    text += std::format("MaxStalls {}\n", m_MaxCount);
    text += std::format("FiniteDifferences {}\n", m_pMath->DescribeSettings());
    text += std::format("LineSearch {}\n", m_pSearch->DescribeSettings());

    // Parameters and their bounds, in the transformed space used by the search
    text += std::format("Parameters {}\n", JoinWords(ParameterNames()));
    text += FormatValues("LowerBounds", m_LowerBounds);
    text += FormatValues("UpperBounds", m_UpperBounds);

    // State carried into the iteration, then close the section, which marks the file as complete enough to resume from
    text += FormatState(CurrentState());
    text += "EndPending\n";

    // Create the file. A file already present is from an earlier attempt at this iteration of the same analysis, since a new analysis does not start while
    // checkpoint files from a previous analysis are present.
    std::ofstream file(CheckpointPath(m_CurIter), std::ios::out | std::ios::trunc);
    file << text;
    file.close();

    // A checkpoint is not required to continue the analysis, so log a problem and carry on
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to write the Fletcher-Reeves checkpoint {}", CheckpointPath(m_CurIter).string()).c_str());
    }

    // A new iteration has started, so no batches have been solved and the analysis is no longer marked as complete
    m_NumBatches = 0;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file of the current iteration. The section starts on a new line, in case an interrupted update left a partial line at the
end of the file. A checkpoint is not required to continue the analysis, so a failure is logged and the analysis carries on.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before the next model solve
    std::ofstream file(CheckpointPath(m_CurIter), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the Fletcher-Reeves checkpoint {}", CheckpointPath(m_CurIter).string()).c_str());
    }
}

/**************************************************************************************************************************************************************
WriteCheckpointSolves()

Appends a batch of model solves, once it is finished. Batches are numbered from zero in each iteration, in the order they are solved.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::WriteCheckpointSolves(int batch, const FletchSolves& solves) {

    std::string text = std::format("BeginSolves {}\n", batch);
    for (std::size_t entry = 0; entry < solves.samples.size(); entry++) {
        // Each line holds the objective and then the parameter values. A parameter set that was not solved has no values.
        std::vector<double> line = { solves.objectives[entry] };
        line.insert(line.end(), solves.samples[entry].begin(), solves.samples[entry].end());
        text += FormatValues("Sample", line);
    }
    text += "EndSolves\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the result of the current iteration, once it is recorded. This is the state carried into the next iteration.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::WriteCheckpointEvaluated(void) {

    AppendToCheckpoint("BeginEvaluated\n" + FormatState(CurrentState()) + "EndEvaluated\n");

    // A completion marker has to follow this section to count
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the file of the final iteration, once the solution loop has ended.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::WriteCheckpointComplete(void) {
    AppendToCheckpoint("Complete\n");
    m_bCheckpointComplete = true;
}

/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, or its pending section is incomplete or malformed.

Later sections are only used if they are complete and valid, so a file that was interrupted while one was being written is read at the status of the section
before it. If a section was written again after such an interruption, the last complete one is used.
**************************************************************************************************************************************************************/
std::optional<FletchCheckpoint> FletchReevesAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file
    enum class Section { None, Pending, Solves, Evaluated };

    // The checkpoint being read, which remembers where it came from
    FletchCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    bool pendingComplete = false;                                       // true once the pending section has been closed
    bool valid = true;                                                  // false if any line of the current section was malformed
    bool complete = false;                                              // true if the completion marker follows the last evaluated section

    // Values of the section being read, kept until the section is known to be complete
    std::optional<int> batch;                                           // Number of a batch of model solves
    FletchSolves solves;                                                // Values of a batch of model solves
    FletchState evaluated;                                              // Values of an evaluated section

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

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

        // Solves section. A batch replaces an earlier one with the same number, and those after it.
        } else if (key == "BeginSolves" && pendingComplete) {
            batch = values.empty() ? std::nullopt : ParseInt(values[0]);
            solves = FletchSolves{};
            valid = true;
            section = Section::Solves;
        } else if (key == "EndSolves" && section == Section::Solves) {
            if (valid && batch && *batch >= 0 && *batch <= std::ssize(checkpoint.solves)) {
                checkpoint.solves.resize(*batch);
                checkpoint.solves.push_back(std::move(solves));
            }
            section = Section::None;

        // Evaluated section, which must be followed by the completion marker for that to count
        } else if (key == "BeginEvaluated" && pendingComplete) {
            evaluated = FletchState{};
            valid = true;
            section = Section::Evaluated;
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            if (valid && StateIsComplete(evaluated, checkpoint.parameterNames.size())) {
                checkpoint.evaluated = std::move(evaluated);
            }
            complete = false;
            section = Section::None;
        } else if (key == "Complete" && section == Section::None) {
            complete = checkpoint.evaluated.has_value();

        // Values within a section
        } else if (section == Section::Pending) {
            valid = valid && ReadPendingValue(key, values, checkpoint);
        } else if (section == Section::Solves) {
            valid = valid && ReadSample(key, values, checkpoint.parameterNames.size(), solves);
        } else if (section == Section::Evaluated) {
            valid = valid && ReadStateValue(key, values, evaluated);
        }

        // Any other line was left by an interrupted update and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || checkpoint.iteration < 0 || !pendingComplete) { return std::nullopt; }

    // Every vector must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.lowerBounds.size() != numberOfParameters || checkpoint.upperBounds.size() != numberOfParameters ||
        !StateIsComplete(checkpoint.state, numberOfParameters)) {
        return std::nullopt;
    }

    // Status of the file, given by its last complete section
    if (complete) { checkpoint.status = FletchCheckpointStatus::Complete; }
    else if (checkpoint.evaluated) { checkpoint.status = FletchCheckpointStatus::Evaluated; }
    else if (!checkpoint.solves.empty()) { checkpoint.status = FletchCheckpointStatus::Solves; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the most recent usable checkpoint. If the file of the most recent iteration is incomplete or unreadable, for example because the analysis was interrupted
while it was being written, the previous iteration is used instead. Returns nothing if no file can be used.
**************************************************************************************************************************************************************/
std::optional<FletchCheckpoint> FletchReevesAlgorithm::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::sort(files.rbegin(), files.rend());

    // Use the first file that can be read and agrees with its file name
    for (const auto& [iteration, path] : files) {
        std::optional<FletchCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->iteration == iteration) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which iteration was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }
    return std::nullopt;
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Max Iterations          : %d\n", m_MaxIter);
    fprintf(pFile, "Max Stalls              : %d\n", m_MaxCount);
    fprintf(pFile, "Convergence Val         : %E\n", m_ConvVal);

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "dObjFunc\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void FletchReevesAlgorithm::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    SetParameterGroup(m_BestAlternative);
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm        : Fletcher-Reeves (Conjugate Gradient)\n");
    fprintf(pFile, "Max Iterations   : %d\n", m_MaxIter);
    fprintf(pFile, "Convergence Val  : %E\n", m_ConvVal);
    fprintf(pFile, "Iterations       : %d\n", m_CurIter);
    fprintf(pFile, "Algorithm Evals  : %d\n", m_AlgCount);
    fprintf(pFile, "Total Evals      : %d\n", m_NumSolves);
    fprintf(pFile, "S-D Restarts     : %d\n", m_NumRestarts);
    fprintf(pFile, "Upper Violations : %d\n", m_NumUprViols);
    fprintf(pFile, "Lower Violations : %d\n", m_NumLwrViols);
    m_pMath->WriteMetrics(pFile);
    m_pSearch->WriteMetrics(pFile);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the analysis resumed from, and the state of its checkpoint
        std::string text = std::format("\nWarm Start       : Resumed from iteration {} ({})\n", m_ResumedIteration, CheckpointStatusName(m_ResumedStatus));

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

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
FLRV_Program()

Optimize the model using the Fletcher-Reeves algorithm.
**************************************************************************************************************************************************************/
void FLRV_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        // Create the Fletcher-Reeves algorithm
        FletchReevesAlgorithm* FRAlg = new FletchReevesAlgorithm();

        // Begin the primary worker operations. This transfers information to the secondary workers
        // and manages the solution process
        FRAlg->Optimize();

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine
        // Create and setup the secondary worker, telling it to configure from MPI
        ModelWorker worker = ModelWorker(true);

        // Start the work in the processor
        worker.WorkMPI();

        // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
    }
} /* end FLRV_Program() */
