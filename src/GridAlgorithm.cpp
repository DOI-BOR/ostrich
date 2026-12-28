/**************************************************************************************************************************************************************

This algorithm will "grid" the objective function surface by evaluating an exhaustive (or nearly exhaustive) set of parameter configurations. Parameter
sets are generated deterministically across a user-specified (or default) number of grid points per parameter, and are dispatched for evaluation in
batches ("mini-grids") that are solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "GridAlgorithm.h"

// Include custom classes
#include "WriteUtility2.h"                                              // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for the checkpoint file
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants


/**************************************************************************************************************************************************************
Checkpoint constants

The grid is a single step, so there is one checkpoint file, OstGridSearch_0.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that a restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr int kSearch = 0;                                              // Number of the only step
constexpr std::string_view kCheckpointStem = "OstGridSearch_";          // Stem of the checkpoint file name
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file name
constexpr std::string_view kCheckpointHeader = "OstrichGridCheckpoint"; // First keyword of the checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of a search.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int search) {
    return NumberedFilePath(kCheckpointStem, search, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(GridCheckpointStatus status) {
    switch (status) {
        case GridCheckpointStatus::Pending: return "pending";
        case GridCheckpointStatus::Evaluated: return "evaluated";
        case GridCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file. The section starts on a new line, in case an interrupted update left a partial line at the end of the file. A
checkpoint is not required to continue the search, so a failure is logged and the search carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before any model is solved
    std::ofstream file(CheckpointPath(kSearch), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the grid checkpoint {}", CheckpointPath(kSearch).string()).c_str());
        return false;
    }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Initializes the grid. First, default grid dimensions (two points per parameter) are assigned, and then the user input file is checked for overriding
values. The grid geometry (per-parameter lower bound, step size and rollover counts used to decode a flat grid index) is computed from the parameter
bounds once the grid dimensions are known.
**************************************************************************************************************************************************************/
GridAlgorithm::GridAlgorithm() {

    FILE* pFile;
    char* pTok;
    char* line;
    char tmp[DEF_STR_SZ];
    int numberOfParameters = m_pParamGroup->GetNumParams();
    IroncladString inputFilename = GetInFileName();

    // Assign the default grid dimensions (two points per parameter)
    m_GridDims = std::vector<int>(numberOfParameters, 2);

    // Read grid algorithm information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile != NULL) {
        // Identify the Grid Algorithm block within the file
        if (CheckToken(pFile, "BeginGridAlg", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndGridAlg", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginGridAlg", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndGridAlg") == NULL) {

                if (strstr(line, "Dimensions") != NULL) {
                    // Extract the number of grid points for each parameter, one-by-one
                    pTok = &line[10];
                    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                        int len = ExtractString(pTok, tmp);
                        len = ValidateExtraction(len, entryParameter, numberOfParameters, "GridAlgorithm::CTOR()");
                        pTok += len;

                        m_GridDims[entryParameter] = atoi(tmp);

                        if (m_GridDims[entryParameter] < 2) {
                            LogError(ERR_FILE_IO, "Invalid grid dimension, defaulting to 2");
                            m_GridDims[entryParameter] = 2;
                        }
                    }
                }
                else if (strstr(line, "EvalsPerIter") != NULL) {
                    // Set the number of grid points evaluated per batch/iteration
                    long long evalsPerIter = 0;
                    sscanf(line, "%s %lld", tmp, &evalsPerIter);
                    m_MiniSize = evalsPerIter;
                }
                else {
                    sprintf(tmp, "Unknown token: %s", line);
                    LogError(ERR_FILE_IO, tmp);
                }

                // Get the next line
                line = GetNxtDataLine(pFile, inputFilename);
            }
        }
        else {
            // The grid algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    }

    // Determine the total grid size and check validity
    m_GridSize = 1;
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        m_GridSize *= m_GridDims[entryParameter];
    }

    if (m_GridSize < 1) {
        LogError(ERR_FILE_IO, "Invalid grid size");
        ExitProgram(1);
    }

    // Assign a default batch size if one was not specified (or was invalid)
    if (m_MiniSize <= 0) {
        int numberOfMpiProcesses;
        MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
        m_MiniSize = (long long)10 * numberOfParameters * numberOfMpiProcesses;
    }
    
    if (m_MiniSize > m_GridSize) { m_MiniSize = m_GridSize; }

    // Determine the number of batches/iterations required to cover the entire grid
    SetNumberOfIterations();

    // Compute the per-parameter bounds and step size, and the rollover counts used to
    // decode a flat grid index into per-parameter indices (mixed-radix decomposition)
    m_Lwr = std::vector<double>(numberOfParameters, 0.00);
    m_Upr = std::vector<double>(numberOfParameters, 0.00);
    m_StepSize = std::vector<double>(numberOfParameters, 0.00);
    m_Rval = std::vector<long long>(numberOfParameters, 0);

    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParameter);
        double upr = temp->GetUpperBoundTransformed();
        double lwr = temp->GetLowerBoundTransformed();
        double dim = (double)m_GridDims[entryParameter];

        m_Lwr[entryParameter] = lwr;
        m_Upr[entryParameter] = upr;
        m_StepSize[entryParameter] = (upr - lwr) / (dim - 1.00);
    }

    m_Rval[numberOfParameters - 1] = m_GridDims[numberOfParameters - 1];
    for (int entryParameter = numberOfParameters - 2; entryParameter >= 0; entryParameter--) {
        m_Rval[entryParameter] = m_Rval[entryParameter + 1] * m_GridDims[entryParameter];
    }

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the Grid algorithm and it's member variables
**************************************************************************************************************************************************************/
void GridAlgorithm::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
SetNumberOfIterations()

Sets the total number of iterations of the search: those already finished, and those needed to solve the remaining grid points.
**************************************************************************************************************************************************************/
void GridAlgorithm::SetNumberOfIterations(void) {

    const long long numLeft = m_GridSize - m_NumPoints;

    // The last iteration is smaller than the others if the points can't be divided evenly
    m_NumIters = m_CurIter + (int)(numLeft / m_MiniSize);
    if ((numLeft % m_MiniSize) != 0) { m_NumIters++; }
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets values into the parameter group, which is used when the results are written.
**************************************************************************************************************************************************************/
void GridAlgorithm::SetParameterGroup(const std::vector<double>& parameters) {
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        m_pParamGroup->GetParamPtr(entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if a checkpoint file of a grid search is in the working directory.
**************************************************************************************************************************************************************/
bool GridAlgorithm::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the name of the checkpoint file, for messages to the user.
**************************************************************************************************************************************************************/
std::string GridAlgorithm::CheckpointFilePattern(void) {
    return CheckpointPath(kSearch).filename().string();
}

/**************************************************************************************************************************************************************
DescribeProgress()

Formats the progress of the search. Every section of the checkpoint holds these lines, so the last complete section is all that is needed to continue.
**************************************************************************************************************************************************************/
std::string GridAlgorithm::DescribeProgress(void) {

    // Finished iterations and grid points
    std::string text = std::format("Iterations {}\n", m_CurIter);
    text += std::format("Points {}\n", m_NumPoints);

    // Best solution, which is empty before the first iteration is finished (no space is written after the keyword then)
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative" + std::string(m_BestAlternative.empty() ? "" : " ") + FormatRoundTrip(m_BestAlternative) + "\n";
    return text;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Appends the settings of the analysis, the parameters with their bounds, and the progress of the search. This is written once when the search starts, which
creates the file, and once each time the search is resumed. When reading, the last pending section replaces the sections before it.
**************************************************************************************************************************************************************/
void GridAlgorithm::WriteCheckpointPending(void) {

    // A new file starts by identifying the file format and the step
    std::string text;
    if (!CheckpointsExist()) {
        text += std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
        text += std::format("Search {}\n", kSearch);
    }
    text += "BeginPending\n";

    // Gather the parameter names and dimensions, each preceded by a space
    std::string names;
    std::string dimensions;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        names += std::format(" {}", m_pParamGroup->GetParamPtr(entryParameter)->GetName());
        dimensions += std::format(" {}", m_GridDims[entryParameter]);
    }

    // Settings of the analysis, using the same keywords as the input file
    text += "Dimensions" + dimensions + "\n";
    text += std::format("EvalsPerIter {}\n", m_MiniSize);

    // Parameters and their bounds, which position the grid
    text += "Parameters" + names + "\n";
    text += "LowerBounds " + FormatRoundTrip(m_Lwr) + "\n";
    text += "UpperBounds " + FormatRoundTrip(m_Upr) + "\n";

    // Progress of the search
    text += DescribeProgress() + "EndPending\n";
    AppendToCheckpoint(text);

    // The search is under way, so it is no longer marked as finished
    m_bCheckpointEvaluated = false;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the progress of the search after an iteration, once the iteration has been solved and recorded.
**************************************************************************************************************************************************************/
void GridAlgorithm::WriteCheckpointResults(void) {
    AppendToCheckpoint("BeginResults\n" + DescribeProgress() + "EndResults\n");
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the final result of the search, once every grid point has been solved and recorded.
**************************************************************************************************************************************************************/
void GridAlgorithm::WriteCheckpointEvaluated(void) {
    m_bCheckpointEvaluated = AppendToCheckpoint("BeginEvaluated\n" + DescribeProgress() + "EndEvaluated\n");
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker, once the analysis has ended.
**************************************************************************************************************************************************************/
void GridAlgorithm::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint("Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of the checkpoint file, given its keyword and the values that follow it.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadProgressValue()

Reads a line written by DescribeProgress(). Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadProgressValue(const std::string& key, std::span<const std::string> values, GridProgress& progress) {

    // The best solution has one value per parameter, or none before the first iteration is finished
    if (key == "BestAlternative") {
        std::optional<std::vector<double>> vector = ParseDoubles(values);
        if (vector) { progress.bestAlternative = std::move(*vector); }
        return vector.has_value();
    }

    // All other lines hold a single number
    const std::optional<double> value = values.size() == 1 ? ParseDouble(values[0]) : std::nullopt;
    if (!value) { return false; }

    // Store the value in the matching field
    if (key == "Iterations") { progress.iterations = static_cast<int>(*value); }
    else if (key == "Points") { progress.points = static_cast<long long>(*value); }
    else if (key == "BestObjective") { progress.bestObjective = *value; }
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, GridCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Settings and bounds, which are all numbers
    if (key == "Dimensions" || key == "EvalsPerIter" || key == "LowerBounds" || key == "UpperBounds") {
        std::optional<std::vector<double>> vector = ParseDoubles(values);
        if (!vector || vector->empty()) { return false; }

        // Store the values in the matching field
        if (key == "Dimensions") { checkpoint.dimensions.assign(vector->begin(), vector->end()); }
        else if (key == "EvalsPerIter") { checkpoint.evalsPerIteration = static_cast<long long>(vector->front()); }
        else if (key == "LowerBounds") { checkpoint.lowerBounds = std::move(*vector); }
        else { checkpoint.upperBounds = std::move(*vector); }
        return true;
    }

    // The remaining lines are the progress of the search
    return ReadProgressValue(key, values, checkpoint.progress);
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads the checkpoint file. The last complete section gives the progress of the search. Returns nothing if the file is not a checkpoint of this version, has no
complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored.
**************************************************************************************************************************************************************/
std::optional<GridCheckpoint> GridAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Contents of the file, and the values of the section being read. The latter are discarded if the section is never closed.
    GridCheckpoint checkpoint;                                          // Contents up to the last complete section
    GridCheckpoint pending;                                             // Pending section being read
    GridProgress progress;                                              // Progress in the results or evaluated section being read

    // State of the reader
    std::string section;                                                // Name of the section the current line belongs to, empty between sections
    int version = 0;                                                    // Version of the file format
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == kCheckpointHeader) {
            version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending" || key == "BeginResults" || key == "BeginEvaluated") {
            section = key.substr(std::string_view("Begin").size());
            pending = GridCheckpoint{};
            progress = GridProgress{};
            valid = true;

        // End of a section, which now takes effect. A malformed section means the file is not usable.
        } else if (!section.empty() && key == "End" + section) {
            if (!valid) { return std::nullopt; }

            if (section == "Pending") {
                // The settings and progress replace everything before them
                checkpoint = std::move(pending);
                started = true;
            } else {
                // The progress can only move forward from an earlier section
                if (!started || progress.points < checkpoint.progress.points) { return std::nullopt; }
                checkpoint.progress = std::move(progress);
                if (section == "Evaluated") { checkpoint.status = GridCheckpointStatus::Evaluated; }
            }
            section.clear();

        // Completion marker, which only counts after the final result
        } else if (key == "Complete" && section.empty()) {
            if (checkpoint.status == GridCheckpointStatus::Evaluated) { checkpoint.status = GridCheckpointStatus::Complete; }

        // Values of the current section
        } else if (section == "Pending") {
            valid = valid && ReadPendingValue(key, values, pending);
        } else if (!section.empty()) {
            valid = valid && ReadProgressValue(key, values, progress);
        }

        // Any other line was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (version != kCheckpointVersion || !started) { return std::nullopt; }

    // The settings and bounds must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.dimensions.size() != numberOfParameters || checkpoint.lowerBounds.size() != numberOfParameters ||
        checkpoint.upperBounds.size() != numberOfParameters) {
        return std::nullopt;
    }

    // The best solution must hold one value per parameter, and must exist once any point is finished
    const std::vector<double>& best = checkpoint.progress.bestAlternative;
    if ((!best.empty() && best.size() != numberOfParameters) || (best.empty() && checkpoint.progress.points > 0)) {
        return std::nullopt;
    }

    // Return the checkpoint to the calling function
    checkpoint.file = path;
    checkpoint.version = version;
    return checkpoint;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output file is started and the start of the search is checkpointed. The grid points are solved by Optimize().
**************************************************************************************************************************************************************/
void GridAlgorithm::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("GridAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(),
                GetNumObservations());
    WriteStartingMetrics();

    // Checkpoint the start of the search
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- If the number of evaluations per iteration changed, the remaining grid points are solved with the new number. The default depends on the number of processes,
  so this also happens if that changed.
- If the dimensions or the parameter bounds changed, the points of the previous grid are not the points of the new one, so the new grid is solved from its
  first point. The best solution so far is kept if it is inside the new bounds, and iterations are numbered on from the previous grid.
Nothing is written to the checkpoint if there is nothing left to solve.
**************************************************************************************************************************************************************/
void GridAlgorithm::RestoreCheckpoint(GridCheckpoint checkpoint) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} after iteration {} ({})", checkpoint.file.filename().string(), checkpoint.progress.iterations,
                             CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, for the grid points to have the same meaning
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Progress of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_CurIter = checkpoint.progress.iterations;
    m_NumPoints = checkpoint.progress.points;
    m_BestObjective = checkpoint.progress.bestObjective;
    m_BestAlternative = std::move(checkpoint.progress.bestAlternative);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Grid. Its points are set by the dimensions and the parameter bounds.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    bool gridChanged = false;                                           // true if the points of the grid changed
    bool bestInside = true;                                             // false if the best solution is outside the new bounds
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        const std::string& name = checkpoint.parameterNames[entryParameter];

        // Report a changed number of grid points
        if (checkpoint.dimensions[entryParameter] != m_GridDims[entryParameter]) {
            gridChanged = true;
            note(std::format("Dimension of {} changed from {} to {}", name, checkpoint.dimensions[entryParameter], m_GridDims[entryParameter]));
        }

        // Report changed bounds
        if (checkpoint.lowerBounds[entryParameter] != m_Lwr[entryParameter] || checkpoint.upperBounds[entryParameter] != m_Upr[entryParameter]) {
            gridChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", name, checkpoint.lowerBounds[entryParameter],
                             checkpoint.upperBounds[entryParameter], m_Lwr[entryParameter], m_Upr[entryParameter]));

            // Check the best solution against the new bounds. Rounding can place the last grid point just past a bound, so allow for a tiny difference.
            const double tolerance = 1e-9 * (m_Upr[entryParameter] - m_Lwr[entryParameter]);
            if (!m_BestAlternative.empty() && (m_BestAlternative[entryParameter] < m_Lwr[entryParameter] - tolerance ||
                                               m_BestAlternative[entryParameter] > m_Upr[entryParameter] + tolerance)) {
                bestInside = false;
            }
        }
    }

    if (gridChanged) {
        // Solve the new grid from its first point
        m_NumPoints = 0;
        note(std::format("The grid changed, so all {} points of the new grid will be solved", m_GridSize));

        // A best solution outside the new bounds is not allowed. It will be replaced by a point of the new grid.
        if (!bestInside) {
            m_BestAlternative.clear();
            m_BestObjective = std::numeric_limits<double>::infinity();
            note("The previous best solution is outside the new bounds and was dropped");
        }

    } else if (checkpoint.evalsPerIteration != m_MiniSize) {
        // Same grid, solved in iterations of a different size
        note(std::format("EvalsPerIter changed from {} to {}", checkpoint.evalsPerIteration, m_MiniSize));
    }

    // Count the iterations needed to finish the grid
    SetNumberOfIterations();

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the search resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedIteration = m_CurIter;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointEvaluated = (checkpoint.status != GridCheckpointStatus::Pending);
    m_bCheckpointComplete = (checkpoint.status == GridCheckpointStatus::Complete);

    // The interrupted iteration may have been recorded just before the search stopped. This only matters if it is repeated with the same points.
    m_bCheckRecord = !gridChanged && checkpoint.evalsPerIteration == m_MiniSize;

    // Checkpoint the reconciled setup, if the search continues
    if (m_NumPoints < m_GridSize) {
        WriteCheckpointPending();
    }
}

/**************************************************************************************************************************************************************
CreateSamples()

Creates the grid points of the next iteration, starting from the first point that is not finished. The last iteration holds the points that are left.
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> GridAlgorithm::CreateSamples(void) {

    // Number of points in the iteration
    const long long batchSize = std::min(m_GridSize - m_NumPoints, m_MiniSize);

    // Generate the batch of grid points to be solved
    std::vector<std::vector<double>> samples;
    for (long long entryPoint = 0; entryPoint < batchSize; entryPoint++) {
        // Compute the value of each parameter from the position of the point in the grid
        std::vector<double> point;
        for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
            point.push_back(GetGridVal(m_NumPoints + entryPoint, entryParameter));
        }

        samples.push_back(point);
    }

    return samples;
}

/**************************************************************************************************************************************************************
EvaluateIteration()

Solves the next batch ("mini-grid") of grid points, revises the best solution, and records and checkpoints the iteration. The record is skipped if the
iteration was already recorded before the search was interrupted.
**************************************************************************************************************************************************************/
void GridAlgorithm::EvaluateIteration(void) {

    // Create the grid points to be solved
    const std::vector<std::vector<double>> samples = CreateSamples();

    // Evaluate the batch. This is dispatched across all available MPI workers by the base class.
    std::vector<double> objectives(samples.size(), INFINITY);
    ManageSingleObjectiveIterations(samples, 0, m_pParamGroup->GetNumParams(), objectives);

    // Determine the best and median objectives within the batch
    double batchBestObjective;
    int batchBestIndex;
    GetBestSingleObjective(objectives, batchBestObjective, batchBestIndex);

    // CalcMedian() sorts its input in place, so operate on a scratch copy
    std::vector<double> objectivesScratch = objectives;
    double median = CalcMedian(objectivesScratch.data(), (int)objectivesScratch.size());

    // Update the global best, if improved by this batch
    if (m_BestAlternative.empty() || batchBestObjective < m_BestObjective) {
        m_BestObjective = batchBestObjective;
        m_BestAlternative = samples[batchBestIndex];
    }

    // Advance past the finished points
    m_CurIter++;
    m_NumPoints += (long long)samples.size();

    // Write the iteration result to the log file, with the best solution in the parameter group. Only the first iteration after resuming can already be there.
    SetParameterGroup(m_BestAlternative);
    if (!m_bCheckRecord || !IsIterationRecorded(m_CurIter)) {
        WriteRecord2(m_CurIter, m_BestObjective, median, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }
    m_bCheckRecord = false;

    // Checkpoint the finished iteration
    WriteCheckpointResults();
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using the Grid algorithm (exhaustive search). Grid points are generated and evaluated in batches ("mini-grids"), with
each batch dispatched to the available MPI workers using the shared work-farming functionality provided by the Algorithm base class.

The search is checkpointed after every iteration. When warm starting, the previous model solves are loaded into the cache and the search continues from the
first grid point after the last finished iteration. The cache is only checked if caching is enabled in the input file; otherwise the points of an interrupted
iteration are solved again.

The checkpoint file is never deleted. A new analysis (without warm start) stops with an error if a checkpoint file from a previous analysis is present, so that
it is neither overwritten nor mistaken for the checkpoint of the new analysis.
**************************************************************************************************************************************************************/
void GridAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<GridCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadCheckpointFile(CheckpointPath(kSearch));
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable grid checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("A checkpoint file from a previous grid analysis ({}) was found in {}. To resume that analysis, set OstrichWarmStart to "
                                  "yes. To start a new analysis, move or delete this file first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Restore the previous search, or start a new one
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }

    // Main optimization loop. Each iteration evaluates a batch of grid points. A finished search that was resumed goes straight past it.
    while (m_NumPoints < m_GridSize) {
        const long long pointsBefore = m_NumPoints;
        const int solvesBefore = m_NumSolves;
        EvaluateIteration();

        // Count the solves made by the first iteration after resuming, for the ending metrics
        if (m_bResumed && m_ResumedSolves < 0) {
            m_ResumedSolves = m_NumSolves - solvesBefore;
            m_ResumedPoints = m_NumPoints - pointsBefore;
        }
    }

    // Checkpoint the final result and mark the end of the analysis, unless a resumed analysis was already finished
    if (!m_bCheckpointEvaluated) { WriteCheckpointEvaluated(); }
    if (!m_bCheckpointComplete) { WriteCheckpointComplete(); }

    // Terminate the secondary workers and let them clean up.
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();

} /* end Optimize() */

/**************************************************************************************************************************************************************
GetGridVal()

Compute value of parameter (paramIndex) at flat grid location (gridIndex), via mixed-radix decomposition of the flat index using the rollover counts
computed from the grid dimensions.
**************************************************************************************************************************************************************/
double GridAlgorithm::GetGridVal(long long gridIndex, int paramIndex) {
    int last = (int)m_GridDims.size() - 1;
    long long idx;

    if (paramIndex == last) {
        idx = gridIndex % m_Rval[paramIndex];
    }
    else {
        idx = (gridIndex % m_Rval[paramIndex]) / m_Rval[paramIndex + 1];
    }

    return (m_Lwr[paramIndex] + m_StepSize[paramIndex] * (double)idx);
} /* end GetGridVal() */

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the grid.
**************************************************************************************************************************************************************/
void GridAlgorithm::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Log the algorithm setup information
    fprintf(pFile, "Grid Size               : %lld\n", m_GridSize);

    fprintf(pFile, "Grid Dimensions         : ");
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        fprintf(pFile, "%d", m_GridDims[entryParameter]);
        if (entryParameter < (numberOfParameters - 1)) fprintf(pFile, " by ");
    }
    fprintf(pFile, "\n");

    fprintf(pFile, "Evals Per Iteration     : %lld\n", m_MiniSize);
    fprintf(pFile, "Max Iterations          : %d\n", m_NumIters);

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Median\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void GridAlgorithm::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information, with the best solution in the parameter group
    SetParameterGroup(m_BestAlternative);
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Grid Algorithm (Exhaustive Search)\n");
    fprintf(pFile, "Max Iterations          : %d\n", m_NumIters);
    fprintf(pFile, "Actual Iterations       : %d\n", m_CurIter);
    fprintf(pFile, "Grid Size               : %lld\n", m_GridSize);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed after iteration {} ({})\n", m_ResumedIteration,
                                       CheckpointStatusName(m_ResumedStatus));

        // Model solves made by the first iteration after resuming. Fewer than the number of points means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of {} grid points solved to complete iteration {}\n", m_ResumedSolves, m_ResumedPoints,
                                m_ResumedIteration + 1);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
GRID_Program()

Optimize the model using the Grid algorithm (exhaustive search).
**************************************************************************************************************************************************************/
void GRID_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the grid algorithm
       GridAlgorithm *Grid = new GridAlgorithm();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       Grid->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
} /* end GRID_Program() */
