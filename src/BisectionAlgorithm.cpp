/**************************************************************************************************************************************************************

The Bisection algorithm optimizes one parameter at a time via simple bisection (a coordinate-descent style search). For each parameter, the algorithm 
subdivides the parameter's bounded range into quadrants, evaluates the objective function at the resulting quadrant boundaries, and repeatedly discards 
the quadrant(s) least likely to contain the optimum. Parameters are processed one at a time (holding all other parameters fixed at their current best 
values) and the full cycle through all parameters is repeated for a configurable number of outer iterations, with a random perturbation of parameter 
values in between the first and second outer iterations onward.

**************************************************************************************************************************************************************/

// Include the class header
#include "BisectionAlgorithm.h"

// Include custom classes
#include "ReadUtility.h"                                                // Checkpoint parsing functions
#include "WriteUtility2.h"                                              // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <algorithm>                                                    // std::clamp, std::max and the std::ranges algorithms
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <functional>                                                   // std::ranges::greater, for ordering checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <utility>                                                      // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants

The search is checkpointed to one file per outer iteration, OstBisIteration_<i>.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that a restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstBisIteration_";        // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichBisCheckpoint";  // First keyword of every checkpoint file

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of an outer iteration.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int iteration) {
    return NumberedFilePath(kCheckpointStem, iteration, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(BisCheckpointStatus status) {
    switch (status) {
        case BisCheckpointStatus::Pending: return "pending";
        case BisCheckpointStatus::Evaluated: return "evaluated";
        case BisCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file of an iteration, creating the file if needed. A checkpoint is not required to continue the search, so a failure is
logged and the search carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool AppendToCheckpoint(int iteration, const std::string& section) {

    // Start on a new line if the file already exists, in case an interrupted update left a partial line at its end
    const std::filesystem::path path = CheckpointPath(iteration);
    const bool exists = std::filesystem::exists(path);

    // Write the whole section at once, then close the file so that it is on disk before the search continues
    std::ofstream file(path, std::ios::out | std::ios::app);
    file << (exists ? "\n" : "") << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the bisection checkpoint {}", path.string()).c_str());
        return false;
    }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. First, all parameters are assigned default values and then the user input file is checked for overriding values.
**************************************************************************************************************************************************************/
BisectionAlgorithm::BisectionAlgorithm() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    // Read bisection information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile != NULL) {
        // Identify the Bisection block within the file
        if (CheckToken(pFile, "BeginBisectionAlg", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndBisectionAlg", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginBisectionAlg", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndBisectionAlg") == NULL) {

                if (strstr(line, "ConvergenceVal") != NULL) {
                    // Set the convergence value
                    sscanf(line, "%s %lf", tmp, &m_ConvVal);
                }
                else if (strstr(line, "MaxOuterIterations") != NULL) {
                    // Set the number of outer iterations
                    sscanf(line, "%s %d", tmp, &m_MaxOuter);
                }
                else if (strstr(line, "MaxInnerIterations") != NULL) {
                    // Set the number of inner iterations
                    sscanf(line, "%s %d", tmp, &m_MaxInner);
                }

                // Get the next line
                line = GetNxtDataLine(pFile, inputFilename);
            }
        }
        else {
            // The bisection algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    }

    // Perform setup checks of the configuration file
    if (m_MaxOuter <= 0) {
        LogError(ERR_FILE_IO, "Invalid number of outer iterations");
        ExitProgram(1);
    }

    if (m_MaxInner <= 0) {
        LogError(ERR_FILE_IO, "Invalid number of inner iterations");
        ExitProgram(1);
    }

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the Bisection algorithm and it's member variables
**************************************************************************************************************************************************************/
void BisectionAlgorithm::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
BuildCandidate()

Builds a full parameter vector by copying the base values and substituting a single parameter's value. Used to construct the independent trial 
evaluations needed at each step of the bisection search.
**************************************************************************************************************************************************************/
std::vector<double> BisectionAlgorithm::BuildCandidate(std::vector<double> baseValues, int paramIndex, double paramValue) {

    std::vector<double> candidate = baseValues;
    candidate[paramIndex] = paramValue;
    return candidate;
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Sets values into the parameter group, which is used when the results are written.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::SetParameterGroup(const std::vector<double>& parameters) {
    for (std::size_t entryParameter = 0; entryParameter < parameters.size(); entryParameter++) {
        m_pParamGroup->GetParamPtr((int)entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a bisection analysis are in the working directory.
**************************************************************************************************************************************************************/
bool BisectionAlgorithm::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstBisIteration_<iteration>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string BisectionAlgorithm::CheckpointFilePattern(void) {
    return std::format("{}<iteration>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
DescribeState()

Formats the state of the search. The pending and evaluated sections both hold these lines.
**************************************************************************************************************************************************************/
std::string BisectionAlgorithm::DescribeState(void) {

    // What the iteration does, with yes and no written as 1 and 0
    std::string text = std::format("SearchParameters {}\n", m_bSearchParameters ? 1 : 0);
    text += std::format("BestSolved {}\n", m_bBestSolved ? 1 : 0);

    // Points and random numbers used so far
    text += std::format("Evaluations {}\n", m_AlgCount);
    text += std::format("RandomNumbers {}\n", m_NumRandoms);

    // Best solution, and the values the search starts from
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative " + FormatRoundTrip(m_BestAlternative) + "\n";
    text += "CurrentValues " + FormatRoundTrip(m_CurrentValues) + "\n";
    return text;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Writes the pending section of the current iteration: the setup, and the state at the start of the iteration. If the file already exists, the section is added
to it and replaces the sections before it when reading. This happens when an interrupted iteration has to be started again.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::WriteCheckpointPending(void) {

    // Identify the file format and the iteration
    std::string text = std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    text += std::format("Iteration {}\n", m_CurIter);
    text += "BeginPending\n";

    // Settings of the analysis, using the same keywords as the input file
    text += std::format("MaxOuterIterations {}\n", m_MaxOuter);
    text += std::format("MaxInnerIterations {}\n", m_NumInner);
    text += std::format("ConvergenceVal {}\n", m_ConvVal);

    // Parameter names, each preceded by a space
    text += "Parameters";
    for (const std::string& name : ParameterNames()) {
        text += " " + name;
    }

    // Parameter bounds, then the state of the search
    text += "\nLowerBounds " + FormatRoundTrip(m_LowerBounds) + "\n";
    text += "UpperBounds " + FormatRoundTrip(m_UpperBounds) + "\n";
    text += DescribeState() + "EndPending\n";
    AppendToCheckpoint(m_CurIter, text);

    // A new iteration has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the points of a batch with their objectives, once the batch has been solved. The section is numbered by its position in the iteration.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::WriteCheckpointResults(const BisBatch& batch) {

    std::string text = std::format("BeginResults {}\n", m_NumBatches);

    // Write each point on its own line, with the objective before the parameter values
    for (std::size_t entryPoint = 0; entryPoint < batch.points.size(); entryPoint++) {
        text += std::format("Result {} {}\n", batch.objectives[entryPoint], FormatRoundTrip(batch.points[entryPoint]));
    }

    // Close the section, which marks the batch as solved
    text += "EndResults\n";
    AppendToCheckpoint(m_CurIter, text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the state at the end of the current iteration, once the iteration has been recorded.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::WriteCheckpointEvaluated(void) {
    AppendToCheckpoint(m_CurIter, "BeginEvaluated\n" + DescribeState() + "EndEvaluated\n");
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final iteration, once the analysis has ended.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint(m_CurIter, "Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of a checkpoint file, given its keyword and the values that follow it, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadStateValue()

Reads a line written by DescribeState().
**************************************************************************************************************************************************************/
bool ReadStateValue(const std::string& key, std::span<const std::string> values, BisState& state) {

    // Every line holds one or more numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers || numbers->empty()) { return false; }

    // Lines holding one value per parameter
    if (key == "BestAlternative") { state.bestAlternative = std::move(*numbers); return true; }
    if (key == "CurrentValues") { state.currentValues = std::move(*numbers); return true; }

    // The remaining lines hold a single number
    const double value = numbers->front();
    if (key == "SearchParameters") { state.searchParameters = (value != 0); }
    else if (key == "BestSolved") { state.bestSolved = (value != 0); }
    else if (key == "Evaluations") { state.evaluations = static_cast<int>(value); }
    else if (key == "RandomNumbers") { state.randomNumbers = static_cast<long long>(value); }
    else if (key == "BestObjective") { state.bestObjective = value; }
    else { return false; }
    return numbers->size() == 1;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, BisCheckpoint& checkpoint) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        checkpoint.setup.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Everything else is numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers || numbers->empty()) { return false; }

    // Settings, which hold a single number
    if (key == "MaxOuterIterations") { checkpoint.setup.maxOuter = static_cast<int>(numbers->front()); }
    else if (key == "MaxInnerIterations") { checkpoint.setup.maxInner = static_cast<int>(numbers->front()); }
    else if (key == "ConvergenceVal") { checkpoint.setup.convergenceValue = numbers->front(); }

    // Bounds, which hold one value per parameter
    else if (key == "LowerBounds") { checkpoint.setup.lowerBounds = std::move(*numbers); }
    else if (key == "UpperBounds") { checkpoint.setup.upperBounds = std::move(*numbers); }

    // The remaining lines are the state of the search
    else { return ReadStateValue(key, values, checkpoint.state); }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, has no complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored. If the file holds more than one
pending section, the iteration was started again, so the last one replaces the sections before it.
**************************************************************************************************************************************************************/
std::optional<BisCheckpoint> BisectionAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Contents of the file, and the section being read. The latter is discarded if the section is never closed.
    BisCheckpoint checkpoint;                                           // Contents up to the last complete section
    BisCheckpoint scratch;                                              // Pending or evaluated section being read
    BisBatch batch;                                                     // Results section being read

    // State of the reader
    std::string section;                                                // Name of the section the current line belongs to, empty between sections
    int version = 0;                                                    // Version of the file format
    int iteration = -1;                                                 // Iteration given in the file
    std::optional<int> batchNumber;                                     // Number of the current results section
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. Unreadable values are rejected below. A header also ends a section that was interrupted.
        if (key == kCheckpointHeader) {
            version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);
            section.clear();
        } else if (key == "Iteration" && section.empty()) {
            iteration = values.empty() ? -1 : ParseInt(values[0]).value_or(-1);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending" || key == "BeginResults" || key == "BeginEvaluated") {
            section = key.substr(std::string_view("Begin").size());
            batchNumber = values.empty() ? std::nullopt : ParseInt(values[0]);
            scratch = BisCheckpoint{};
            batch = BisBatch{};
            valid = true;

        // End of the pending section, which replaces everything before it
        } else if (key == "EndPending" && section == "Pending") {
            if (!valid) { return std::nullopt; }
            checkpoint = std::move(scratch);
            started = true;
            section.clear();

        // End of a results section. The batches must follow each other.
        } else if (key == "EndResults" && section == "Results") {
            if (!valid || !started || batch.points.empty() || batchNumber != static_cast<int>(checkpoint.batches.size()) + 1) { return std::nullopt; }
            checkpoint.batches.push_back(std::move(batch));
            section.clear();

        // End of the evaluated section, which replaces the state
        } else if (key == "EndEvaluated" && section == "Evaluated") {
            if (!valid || !started) { return std::nullopt; }
            checkpoint.state = std::move(scratch.state);
            checkpoint.status = BisCheckpointStatus::Evaluated;
            section.clear();

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete" && section.empty()) {
            if (checkpoint.status == BisCheckpointStatus::Evaluated) { checkpoint.status = BisCheckpointStatus::Complete; }

        // Values of the pending and evaluated sections
        } else if (section == "Pending") {
            valid = valid && ReadPendingValue(key, values, scratch);
        } else if (section == "Evaluated") {
            valid = valid && ReadStateValue(key, values, scratch.state);

        // Values of a results section. Each line has the objective, then one value per parameter.
        } else if (section == "Results") {
            const std::optional<std::vector<double>> numbers = ParseDoubles(values);
            valid = valid && key == "Result" && numbers && numbers->size() == checkpoint.setup.parameterNames.size() + 1;
            if (valid) {
                batch.objectives.push_back(numbers->front());
                batch.points.emplace_back(numbers->begin() + 1, numbers->end());
            }
        }

        // Any other line was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (version != kCheckpointVersion || !started || checkpoint.setup.maxInner < 1) { return std::nullopt; }

    // Every vector must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.setup.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.setup.lowerBounds.size() != numberOfParameters || checkpoint.setup.upperBounds.size() != numberOfParameters ||
        checkpoint.state.bestAlternative.size() != numberOfParameters || checkpoint.state.currentValues.size() != numberOfParameters) {
        return std::nullopt;
    }

    // Return the checkpoint to the calling function
    checkpoint.file = path;
    checkpoint.version = version;
    checkpoint.iteration = iteration;
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the checkpoint of the most recent iteration. If that file is incomplete or unreadable, for example because the analysis was interrupted while it was
being written, the checkpoint of the previous iteration is used instead. Returns nothing if no usable checkpoint is found.
**************************************************************************************************************************************************************/
std::optional<BisCheckpoint> BisectionAlgorithm::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent iteration
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, std::ranges::greater{}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    for (const auto& [iteration, path] : files) {
        std::optional<BisCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->iteration == iteration) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which iteration was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }

    // No usable checkpoint was found
    return std::nullopt;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output file is started, and the initial parameter values are checkpointed as the pending state of iteration 0. They are solved by
Optimize().
**************************************************************************************************************************************************************/
void BisectionAlgorithm::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("BisectionAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(),
                GetNumObservations());
    WriteStartingMetrics();

    // The search starts from the initial parameter values, which are the best solution until something better is found
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        m_CurrentValues.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetInitialValueTransformed());
    }
    m_BestAlternative = m_CurrentValues;

    // Iteration 0 only solves the initial point
    m_CurIter = 0;
    m_bSearchParameters = false;
    m_bBestSolved = false;
    m_NumInner = m_MaxInner;
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- Settings take their values from the current input file. An interrupted iteration keeps its number of inner iterations, so that its results can be used.
- If the parameter bounds changed, an interrupted iteration is started again, because its points were placed using the previous bounds. If the best solution is
  outside the new bounds, it is moved inside and solved again at the start of the next iteration. If no iterations are left, one more is added for it.
The results of an interrupted iteration are left in m_RestoredBatches, for SolveBatch().
**************************************************************************************************************************************************************/
void BisectionAlgorithm::RestoreCheckpoint(BisCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} ({})", checkpoint.file.filename().string(), CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, for the points to have the same meaning
    if (checkpoint.setup.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool pending = checkpoint.status == BisCheckpointStatus::Pending; // true if the iteration still has to be finished

    if (checkpoint.setup.maxOuter != m_MaxOuter) {
        note(std::format("MaxOuterIterations changed from {} to {}", checkpoint.setup.maxOuter, m_MaxOuter));
    }
    if (checkpoint.setup.maxInner != m_MaxInner) {
        note(std::format("MaxInnerIterations changed from {} to {}{}", checkpoint.setup.maxInner, m_MaxInner,
                         (pending && checkpoint.state.searchParameters) ? ", starting with the next outer iteration" : ""));
    }
    if (checkpoint.setup.convergenceValue != m_ConvVal) {
        note(std::format("ConvergenceVal changed from {} to {}", checkpoint.setup.convergenceValue, m_ConvVal));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_CurIter = checkpoint.iteration;
    m_bSearchParameters = checkpoint.state.searchParameters;
    m_bBestSolved = checkpoint.state.bestSolved;
    m_NumInner = checkpoint.setup.maxInner;
    m_AlgCount = checkpoint.state.evaluations;

    // Best solution, and the values the iteration started from
    m_BestObjective = checkpoint.state.bestObjective;
    m_BestAlternative = std::move(checkpoint.state.bestAlternative);
    m_CurrentValues = std::move(checkpoint.state.currentValues);

    // Results of an interrupted iteration
    if (pending) { m_RestoredBatches = std::move(checkpoint.batches); }

    // The random sequence starts again from the seed when OSTRICH is started. Skip the numbers that were already used, since the same starting points would
    // lead to the same searches.
    m_NumRandoms = checkpoint.state.randomNumbers;
    for (long long entryNumber = 0; entryNumber < m_NumRandoms; entryNumber++) {
        MyRand();
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    bool boundsChanged = false;                                         // true if any parameter's bounds changed
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        // Report each parameter whose bounds changed
        if (m_LowerBounds[entryParameter] != checkpoint.setup.lowerBounds[entryParameter] ||
            m_UpperBounds[entryParameter] != checkpoint.setup.upperBounds[entryParameter]) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.setup.parameterNames[entryParameter],
                             checkpoint.setup.lowerBounds[entryParameter], checkpoint.setup.upperBounds[entryParameter],
                             m_LowerBounds[entryParameter], m_UpperBounds[entryParameter]));
        }
    }

    if (boundsChanged) {
        // Returns a copy of a parameter set, moved inside the current bounds
        const auto clampToBounds = [this](std::vector<double> values) {
            for (std::size_t entryParameter = 0; entryParameter < values.size(); entryParameter++) {
                values[entryParameter] = std::clamp(values[entryParameter], m_LowerBounds[entryParameter], m_UpperBounds[entryParameter]);
            }
            return values;
        };

        // The results of an interrupted iteration can't be used to continue it, but keep the best of them
        for (const BisBatch& batch : m_RestoredBatches) {
            for (std::size_t entryPoint = 0; entryPoint < batch.points.size(); entryPoint++) {
                if (batch.objectives[entryPoint] < m_BestObjective) {
                    m_BestObjective = batch.objectives[entryPoint];
                    m_BestAlternative = batch.points[entryPoint];
                    m_bBestSolved = true;
                }
            }
            m_AlgCount += (int)batch.points.size();
        }

        // Start the iteration again with the new bounds
        if (!m_RestoredBatches.empty()) {
            m_RestoredBatches.clear();
            note(std::format("Iteration {} was started again because the bounds changed", m_CurIter));
        }
        m_CurrentValues = clampToBounds(m_CurrentValues);

        // A best solution that has to move was never solved at its new position, so it loses its objective
        if (const std::vector<double> moved = clampToBounds(m_BestAlternative); moved != m_BestAlternative) {
            m_BestAlternative = moved;
            m_BestObjective = std::numeric_limits<double>::infinity();
            m_bBestSolved = false;
            note("The previous best solution is outside the new bounds. It was moved inside them and will be solved again");
        }

        // Replace the checkpoint of the interrupted iteration
        if (pending) { WriteCheckpointPending(); }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the search resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedIteration = checkpoint.iteration;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == BisCheckpointStatus::Complete);

    // The iteration may have been recorded just before the search stopped. If it was started again, its new result is always recorded.
    m_bCheckRecord = pending && !boundsChanged;
}

/**************************************************************************************************************************************************************
SolveBatch()

Solves a batch of points, which are independent of one another, and returns their objectives. The results are added to the checkpoint.

If the results of the batch were restored from the checkpoint of an interrupted iteration, they are returned without solving the model. The points must then be
the same as those in the checkpoint, apart from rounding if the analysis was moved to a different computer.
**************************************************************************************************************************************************************/
std::vector<double> BisectionAlgorithm::SolveBatch(const std::vector<std::vector<double>>& points) {

    m_NumBatches++;
    m_AlgCount += (int)points.size();

    BisBatch batch{ points, std::vector<double>(points.size(), INFINITY) };

    if (m_NumBatches <= (int)m_RestoredBatches.size()) {
        // The batch was solved before the interruption. Check that the search is following the same steps.
        const BisBatch& restored = m_RestoredBatches[m_NumBatches - 1];
        bool matches = restored.points.size() == points.size();
        for (std::size_t entryPoint = 0; matches && entryPoint < points.size(); entryPoint++) {
            for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
                const double tolerance = 1e-9 * (m_UpperBounds[entryParameter] - m_LowerBounds[entryParameter]);
                matches = matches && fabs(restored.points[entryPoint][entryParameter] - points[entryPoint][entryParameter]) <= tolerance;
            }
        }

        // Continuing with results of other points would give a wrong answer
        if (!matches) {
            StopWithError(std::format("The results in {} do not match the steps of the search. The file may have been changed.",
                                      CheckpointPath(m_CurIter).filename().string()), ERR_MISMATCH);
        }
        batch.objectives = restored.objectives;

    } else {
        // Solve the points. This is dispatched across all available MPI workers by the base class.
        ManageSingleObjectiveIterations(batch.points, 0, m_NumParams, batch.objectives);
        WriteCheckpointResults(batch);
    }

    // Show the progress of the parameter searches on the console
    if (m_bSearchParameters) {
        for (std::size_t entryPoint = 0; entryPoint < points.size(); entryPoint++) { WriteInnerEval2(++m_NumProgress, 0, '.'); }
    }
    return batch.objectives;
}

/**************************************************************************************************************************************************************
SearchParameter()

Applies bisection to one parameter, holding all other parameters fixed at their current values. The new value of the parameter is only kept if it improves on
the best objective found so far.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::SearchParameter(int entryParam) {

    double Xupr = m_UpperBounds[entryParam];
    double Xlwr = m_LowerBounds[entryParam];
    double Xqtr = Xlwr + 0.25 * (Xupr - Xlwr);
    double Xmid = Xlwr + 0.50 * (Xupr - Xlwr);
    double X3qt = Xlwr + 0.75 * (Xupr - Xlwr);
    double Xmin = m_CurrentValues[entryParam];                          // Best value found for the parameter
    double Fmin = m_BestObjective;                                      // Objective of the best value

    // Assign and evaluate the initial points. These subdivide the domain into 4 quadrants. The 5 points are all
    // independent of one another (each is derived purely from the parameter's bounds) so they can be evaluated together.
    std::vector<std::vector<double>> initialCandidates;
    initialCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xupr));
    initialCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xlwr));
    initialCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xqtr));
    initialCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xmid));
    initialCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, X3qt));

    // Solve the points, then assign the results
    const std::vector<double> initialObjectives = SolveBatch(initialCandidates);
    double Fupr = initialObjectives[0];
    double Flwr = initialObjectives[1];
    double Fqtr = initialObjectives[2];
    double Fmid = initialObjectives[3];
    double F3qt = initialObjectives[4];

    // Perform bisections. Each bisection will reduce the search space by 50%.
    for (int entryInner = 0; entryInner < m_NumInner; entryInner++) {

        // Track which point(s) need to be freshly evaluated this iteration, along with a label indicating where the
        // result of each evaluation should be assigned once the batch completes.
        std::vector<std::vector<double>> pendingCandidates;
        std::vector<int> pendingLabels; // 0 = mid, 1 = qtr, 2 = 3qt

        // is mid-point the current minimum?
        if ((Fmid <= Fupr) && (Fmid <= Flwr) && (Fmid <= Fqtr) && (Fmid <= F3qt)) {
            // store new minimum
            Xmin = Xmid;
            Fmin = Fmid;

            // shrink domain
            Xlwr = Xqtr;
            Flwr = Fqtr;
            Xupr = X3qt;
            Fupr = F3qt;
        }
        // is quarter-point the current minimum?
        else if ((Fqtr <= Fupr) && (Fqtr <= Flwr) && (Fqtr <= Fmid) && (Fqtr <= F3qt)) {
            // store new minimum
            Xmin = Xqtr;
            Fmin = Fqtr;

            // shrink domain
            Xupr = Xmid;
            Fupr = Fmid;
            Xmid = Xqtr;
            Fmid = Fqtr;
        }
        // is three-quarter-point the current minimum?
        else if ((F3qt <= Fupr) && (F3qt <= Flwr) && (F3qt <= Fmid) && (F3qt <= Fqtr)) {
            // store new minimum
            Xmin = X3qt;
            Fmin = F3qt;

            // shrink domain
            Xlwr = Xmid;
            Flwr = Fmid;
            Xmid = X3qt;
            Fmid = F3qt;
        }
        // is upper-bound the current minimum?
        else if ((Fupr <= F3qt) && (Fupr <= Flwr) && (Fupr <= Fmid) && (Fupr <= Fqtr)) {
            // store the new minimum
            Xmin = Xupr;
            Fmin = Fupr;

            // shrink domain
            Xlwr = X3qt;
            Flwr = F3qt;

            // the new mid-point does not coincide with any previously evaluated point, so it needs a fresh evaluation
            Xmid = Xlwr + 0.5 * (Xupr - Xlwr);
            pendingCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xmid));
            pendingLabels.push_back(0);
        }
        // is lower-bound the current minimum?
        else if ((Flwr <= F3qt) && (Flwr <= Fupr) && (Flwr <= Fmid) && (Flwr <= Fqtr)) {
            // store the new minimum
            Xmin = Xlwr;
            Fmin = Flwr;

            // shrink domain
            Xupr = Xqtr;
            Fupr = Fqtr;

            // the new mid-point does not coincide with any previously evaluated point, so it needs a fresh evaluation
            Xmid = Xlwr + 0.5 * (Xupr - Xlwr);
            pendingCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xmid));
            pendingLabels.push_back(0);
        }
        // assume mid-point
        else {
            // store new minimum
            Xmin = Xmid;
            Fmin = Fmid;

            // shrink domain
            Xlwr = Xqtr;
            Flwr = Fqtr;
            Xupr = X3qt;
            Fupr = F3qt;
        }

        // The new quarter points always need to be freshly evaluated, based on the (possibly updated) bounds
        Xqtr = Xlwr + 0.25 * (Xupr - Xlwr);
        pendingCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, Xqtr));
        pendingLabels.push_back(1);

        X3qt = Xlwr + 0.75 * (Xupr - Xlwr);
        pendingCandidates.push_back(BuildCandidate(m_CurrentValues, entryParam, X3qt));
        pendingLabels.push_back(2);

        // Evaluate the pending points together, since they are all independent of one another
        const std::vector<double> pendingObjectives = SolveBatch(pendingCandidates);

        // Assign the results back to the appropriate point
        for (int entryPending = 0; entryPending < (int)pendingCandidates.size(); entryPending++) {
            if (pendingLabels[entryPending] == 0) { Fmid = pendingObjectives[entryPending]; }
            else if (pendingLabels[entryPending] == 1) { Fqtr = pendingObjectives[entryPending]; }
            else { F3qt = pendingObjectives[entryPending]; }
        }
    }

    if (Fmin < m_BestObjective) {
        // Accept the new value of the parameter
        m_CurrentValues[entryParam] = Xmin;

        // Snapshot the full vector at the moment of acceptance. This keeps the logged/displayed solution
        // (m_BestAlternative) always consistent with the logged objective (m_BestObjective), even though
        // m_CurrentValues itself may go on to hold un-accepted, randomly-restarted values for parameters
        // that have not yet been (re-)processed later in this same outer iteration, or in a later outer
        // iteration whose random restart fails to improve on the best solution found so far.
        m_BestObjective = Fmin;
        m_BestAlternative = m_CurrentValues;
    }
    // else the search failed for this parameter; m_CurrentValues[entryParam] is left unchanged
}

/**************************************************************************************************************************************************************
StartIteration()

Starts the next outer iteration, and checkpoints its starting state. The first iteration starts from the initial parameter values, and each later one from a
random point. If every outer iteration has been used, the iteration only solves a best solution that was moved by a warm start.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::StartIteration(void) {

    m_CurIter++;
    m_bSearchParameters = (m_CurIter <= m_MaxOuter);
    m_NumInner = m_MaxInner;

    if (m_CurIter > 1 && m_bSearchParameters) {
        // Randomly perturb every parameter within its bounds ahead of the next cycle through the parameters
        for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
            double range = m_UpperBounds[entryParameter] - m_LowerBounds[entryParameter];
            double r = (double)MyRand() / (double)MY_RAND_MAX;
            m_CurrentValues[entryParameter] = (r * range) + m_LowerBounds[entryParameter];
            m_NumRandoms++;
        }
    }

    // Checkpoint the start of the iteration
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
EvaluateIteration()

Performs the current outer iteration, which applies bisection to every parameter, then records and checkpoints it. If the best solution has no objective yet, it
is solved first. This is the only step of iteration 0. The record is skipped if the iteration was already recorded before the search was interrupted.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::EvaluateIteration(void) {

    m_NumBatches = 0;
    m_NumProgress = 0;

    // Start the progress display of the parameter searches
    if (m_bSearchParameters) {
        WriteInnerEval2(WRITE_BIS, 5 * m_NumParams + m_NumInner * m_NumParams * 2, '.');
    }

    // Solve the best solution, if it is the initial point or was moved by a warm start
    if (!m_bBestSolved) {
        m_BestObjective = SolveBatch({ m_BestAlternative })[0];
        m_bBestSolved = true;
    }
    const double Fold = m_BestObjective;                                // Best objective before the parameters are searched

    // Process one parameter at a time, holding all other parameters fixed at their current values
    if (m_bSearchParameters) {
        for (int entryParam = 0; entryParam < m_NumParams; entryParam++) {
            SearchParameter(entryParam);
        }
        WriteInnerEval2(WRITE_ENDED, 0, '.');
    }

    // The convergence is the improvement made by the iteration, or the objective itself if only one point was solved
    const double convergence = m_bSearchParameters ? fabs(Fold - m_BestObjective) : m_BestObjective;

    // Set the best-known values (not the possibly-still-randomized current values) into the pointer group and write the iteration result to the log file
    SetParameterGroup(m_BestAlternative);
    if (!m_bCheckRecord || !IsIterationRecorded(m_CurIter)) {
        WriteRecord2(m_CurIter, m_BestObjective, convergence, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }

    // Checkpoint the end of the iteration. Restored results only belong to this iteration.
    WriteCheckpointEvaluated();
    m_bCheckRecord = false;
    m_RestoredBatches.clear();
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using the Bisection algorithm.

The search is checkpointed at the start and end of every outer iteration, and after every batch of points. When warm starting, the previous model solves are
loaded into the cache, the search is restored from the most recent checkpoint, and an iteration that was interrupted is completed before the search continues.
The cache is only checked if caching is enabled in the input file; otherwise the points of the interrupted batch are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::Optimize(void) {

    // Get the bounds of each parameter
    m_NumParams = m_pParamGroup->GetNumParams();
    for (int entryParameter = 0; entryParameter < m_NumParams; entryParameter++) {
        m_LowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        m_UpperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<BisCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Find the most recent checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable bisection checkpoint ({}) was found in {}. Warm start requires a previous "
                                      "analysis run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous bisection analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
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

    // Finish the iteration that is already started: iteration 0 of a new search, or an interrupted iteration
    if (!m_bResumed || m_ResumedStatus == BisCheckpointStatus::Pending) {
        const int solvesBefore = m_NumSolves;
        const int pointsBefore = m_AlgCount;
        EvaluateIteration();

        // Count the solves needed to finish an interrupted iteration, for the ending metrics
        if (m_bResumed) {
            m_ResumedSolves = m_NumSolves - solvesBefore;
            m_ResumedPoints = m_AlgCount - pointsBefore;
        }
    }

    // Enter the outer solution loop. One outer iteration corresponds to the application of bisection to every parameter.
    while (m_CurIter < m_MaxOuter || !m_bBestSolved) {
        StartIteration();
        EvaluateIteration();
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further iterations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Max Outer Iterations    : %d\n", m_MaxOuter);
    fprintf(pFile, "Max Inner Iterations    : %d\n", m_MaxInner);

    // Write the parameter to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Convergence\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void BisectionAlgorithm::WriteEndingMetrics(void) {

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
    fprintf(pFile, "Algorithm               : Bisection Method\n");
    fprintf(pFile, "Max Outer Iters          : %d\n", m_MaxOuter);
    fprintf(pFile, "Max Inner Iters          : %d\n", m_MaxInner);
    fprintf(pFile, "Convergence Val          : %E\n", m_ConvVal);
    fprintf(pFile, "Iterations               : %d\n", m_CurIter);
    fprintf(pFile, "Algorithm Evals          : %d\n", m_AlgCount);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start               : Resumed from iteration {} ({})\n", m_ResumedIteration,
                                       CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish an interrupted iteration. The other points were restored from its checkpoint, or found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves  : {} of {} points solved to complete iteration {}\n", m_ResumedSolves, m_ResumedPoints,
                                m_ResumedIteration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note          : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    // Close the log file
    fclose(pFile);
}


/**************************************************************************************************************************************************************
Calibrate()

Solve the Least-Squares minimization problem using the Bisection algorithm.
**************************************************************************************************************************************************************/
/*void BisectionAlgorithm::Calibrate(void) {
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
BIS_Program()

Calibrate the model using the Bisection algorithm.
**************************************************************************************************************************************************************/
void BIS_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the bisection algorithm
       BisectionAlgorithm *BisAlg = new BisectionAlgorithm();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       BisAlg->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
}
