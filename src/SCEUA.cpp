// Include the class header
#include "SCEUA.h"

// Include custom classes
#include "ReadUtility.h"                                                // Checkpoint parsing functions
#include "WriteUtility2.h"                                              // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <algorithm>                                                    // std::clamp, std::min, std::max and the std::ranges algorithms
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for checkpoint files
#include <functional>                                                   // std::ranges::greater, for ordering checkpoint files
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants
#include <system_error>                                                 // std::error_code, for continuing sce.out
#include <utility>                                                      // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants

The search is checkpointed to one file per shuffling loop, OstSceLoop_<n>.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so that a
restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstSceLoop_";             // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichSceCheckpoint";  // First keyword of every checkpoint file
constexpr const char* kSceOutput = "sce.out";                           // Summary file in the format of the FORTRAN implementation

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file of a shuffling loop.
**************************************************************************************************************************************************************/
std::filesystem::path CheckpointPath(int loop) {
    return NumberedFilePath(kCheckpointStem, loop, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(SceCheckpointStatus status) {
    switch (status) {
        case SceCheckpointStatus::Pending: return "pending";
        case SceCheckpointStatus::Evaluated: return "evaluated";
        case SceCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file of a loop, creating the file if needed. A checkpoint is not required to continue the search, so a failure is logged
and the search carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool AppendToCheckpoint(int loop, const std::string& section) {

    // Start on a new line if the file already exists, in case an interrupted update left a partial line at its end
    const std::filesystem::path path = CheckpointPath(loop);
    const bool exists = std::filesystem::exists(path);

    // Write the whole section at once, then close the file so that it is on disk before the search continues
    std::ofstream file(path, std::ios::out | std::ios::app);
    file << (exists ? "\n" : "") << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the SCE checkpoint {}", path.string()).c_str());
        return false;
    }
    return true;
}

/**************************************************************************************************************************************************************
FormatPoint()

Formats a point on one line: a keyword, the objective, then the parameter values.
**************************************************************************************************************************************************************/
std::string FormatPoint(std::string_view keyword, double objective, const std::vector<double>& point) {
    return std::format("{} {} {}\n", keyword, objective, FormatRoundTrip(point));
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Initializes the algorithm. Default values are assigned to the SCEUA control variables and the user input file is checked for overriding values.
**************************************************************************************************************************************************************/
SCEUA::SCEUA() {

    InitFromFile(GetInFileName());

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the SCEUA algorithm and it's member variables
**************************************************************************************************************************************************************/
void SCEUA::Destroy(void) {

    delete [] m_pParams;
    delete [] m_pLower;
    delete [] m_pUpper;

    IncDtorCount();
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of an SCE analysis are in the working directory.
**************************************************************************************************************************************************************/
bool SCEUA::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstSceLoop_<loop>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string SCEUA::CheckpointFilePattern(void) {
    return std::format("{}<loop>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
DescribeState()

Formats the state of the search. The pending and evaluated sections both hold these lines.
**************************************************************************************************************************************************************/
std::string SCEUA::DescribeState(void) {

    // Record the position in the random number sequence, and in sce.out once everything written so far is on disk
    m_State.randomNumbers = GetRandomNumberCount();
    fflush(m_pOut);
    m_State.outputSize = static_cast<long long>(std::filesystem::file_size(kSceOutput));

    // Counters
    std::string text = std::format("Trials {}\n", m_State.trials);
    text += std::format("Evaluations {}\n", m_State.evaluations);
    text += std::format("Solves {}\n", m_State.solves);
    text += std::format("RandomNumbers {}\n", m_State.randomNumbers);
    text += std::format("OutputSize {}\n", m_State.outputSize);

    // Position in the search, with yes and no written as 1 and 0
    text += std::format("NewPopulation {}\n", m_State.newPopulation ? 1 : 0);
    text += std::format("LastComplex {}\n", m_State.lastComplex);
    text += std::format("LastStep {}\n", m_State.lastStep);

    // Best solution, which is kept by the Algorithm class while the search runs
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative " + FormatRoundTrip(m_BestAlternative) + "\n";
    text += "LoopObjectives " + FormatRoundTrip(m_State.loopObjectives) + "\n";

    // Population, in the order used to form the complexes
    text += std::format("Complexes {}\n", m_State.numComplexes);
    text += std::format("PointsPerComplex {}\n", m_State.pointsPerComplex);
    text += std::format("MissingPoints {}\n", m_State.missingPoints);
    text += "StandardDeviations " + FormatRoundTrip(m_State.standardDeviations) + "\n";
    for (std::size_t entryPoint = 0; entryPoint < m_State.population.size(); entryPoint++) {
        text += FormatPoint("Point", m_State.objectives[entryPoint], m_State.population[entryPoint]);
    }
    return text;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Writes the pending section of the current loop: the setup, and the state at the start of the loop. If the file already exists, the section is added to it and
replaces the sections before it when reading. This happens when the parameter bounds change.
**************************************************************************************************************************************************************/
void SCEUA::WriteCheckpointPending(void) {

    // Identify the file format and the loop
    std::string text = std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    text += std::format("Loop {}\n", m_Loop);
    text += "BeginPending\n";

    // Limits and stopping criteria, using the same keywords as the input file
    text += std::format("Budget {}\n", m_Setup.budget);
    text += std::format("LoopStagnationCriteria {}\n", m_Setup.loopStagnation);
    text += std::format("PctChangeCriteria {}\n", m_Setup.pctChange);
    text += std::format("PopConvCriteria {}\n", m_Setup.popConvergence);

    // Structure of the population and its evolution
    text += std::format("NumComplexes {}\n", m_Setup.numComplexes);
    text += std::format("NumPointsPerComplex {}\n", m_Setup.pointsPerComplex);
    text += std::format("NumPointsPerSubComplex {}\n", m_Setup.pointsPerSubComplex);
    text += std::format("NumEvolutionSteps {}\n", m_Setup.evolutionSteps);
    text += std::format("MinNumOfComplexes {}\n", m_Setup.minComplexes);
    text += std::format("UseInitialPoint {}\n", m_Setup.useInitialPoint);
    text += std::format("RandomSeed {}\n", m_Setup.randomSeed);

    // Parameter names, each preceded by a space
    text += "Parameters";
    for (const std::string& name : m_Setup.parameterNames) {
        text += " " + name;
    }

    // Parameter values, then the state of the search
    text += "\nLowerBounds " + FormatRoundTrip(m_Setup.lowerBounds) + "\n";
    text += "UpperBounds " + FormatRoundTrip(m_Setup.upperBounds) + "\n";
    text += "InitialPoint " + FormatRoundTrip(m_Setup.initialPoint) + "\n";
    text += DescribeState() + "EndPending\n";
    AppendToCheckpoint(m_Loop, text);

    // A new loop has started, so the analysis is no longer marked as complete
    m_NumBatches = 0;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the points of a batch with their objectives, once the batch has been solved. The section is numbered by its position after the last state.
**************************************************************************************************************************************************************/
void SCEUA::WriteCheckpointResults(const SceBatch& batch) {

    std::string text = std::format("BeginResults {}\n", m_NumBatches);
    text += std::format("Solves {}\n", batch.solves);

    // Write each point on its own line, with the objective before the parameter values
    for (std::size_t entryPoint = 0; entryPoint < batch.points.size(); entryPoint++) {
        text += FormatPoint("Result", batch.objectives[entryPoint], batch.points[entryPoint]);
    }

    // Close the section, which marks the batch as solved. The search is not finished if points are still being solved.
    text += "EndResults\n";
    AppendToCheckpoint(m_Loop, text);
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the state at the end of the current loop, or after a new population was generated.
**************************************************************************************************************************************************************/
void SCEUA::WriteCheckpointEvaluated(void) {

    AppendToCheckpoint(m_Loop, "BeginEvaluated\n" + DescribeState() + "EndEvaluated\n");

    // Later batches are numbered from this state
    m_NumBatches = 0;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final loop, once the analysis has ended.
**************************************************************************************************************************************************************/
void SCEUA::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint(m_Loop, "Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of a checkpoint file, given its keyword and the values that follow it, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadPoint()

Reads a line written by FormatPoint(), and adds it to the points and objectives.
**************************************************************************************************************************************************************/
bool ReadPoint(std::span<const std::string> values, std::vector<std::vector<double>>& points, std::vector<double>& objectives) {

    // The objective is followed by at least one parameter value
    const std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers || numbers->size() < 2) { return false; }

    // Separate the objective from the parameter values
    objectives.push_back(numbers->front());
    points.emplace_back(numbers->begin() + 1, numbers->end());
    return true;
}

/**************************************************************************************************************************************************************
ReadStateValue()

Reads a line written by DescribeState().
**************************************************************************************************************************************************************/
bool ReadStateValue(const std::string& key, std::span<const std::string> values, SceState& state) {

    // Points of the population
    if (key == "Point") { return ReadPoint(values, state.population, state.objectives); }

    // Every other line holds numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers) { return false; }

    // Lines holding several values. The best solution and standard deviations are empty before the initial population is solved.
    if (key == "BestAlternative") { state.bestAlternative = std::move(*numbers); return true; }
    if (key == "StandardDeviations") { state.standardDeviations = std::move(*numbers); return true; }
    if (key == "LoopObjectives") { state.loopObjectives = std::move(*numbers); return true; }

    // The remaining lines hold a single number
    if (numbers->size() != 1) { return false; }
    const double value = numbers->front();

    // Counters
    if (key == "Trials") { state.trials = static_cast<int>(value); }
    else if (key == "Evaluations") { state.evaluations = static_cast<int>(value); }
    else if (key == "Solves") { state.solves = static_cast<int>(value); }
    else if (key == "RandomNumbers") { state.randomNumbers = static_cast<long long>(value); }
    else if (key == "OutputSize") { state.outputSize = static_cast<long long>(value); }

    // Position in the search, best solution and size of the population
    else if (key == "NewPopulation") { state.newPopulation = (value != 0); }
    else if (key == "LastComplex") { state.lastComplex = static_cast<int>(value); }
    else if (key == "LastStep") { state.lastStep = static_cast<int>(value); }
    else if (key == "BestObjective") { state.bestObjective = value; }
    else if (key == "Complexes") { state.numComplexes = static_cast<int>(value); }
    else if (key == "PointsPerComplex") { state.pointsPerComplex = static_cast<int>(value); }
    else if (key == "MissingPoints") { state.missingPoints = static_cast<int>(value); }
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, SceCheckpoint& checkpoint) {

    SceSetup& setup = checkpoint.setup;

    // Parameter names are kept as text
    if (key == "Parameters") {
        setup.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Everything else is numbers. An empty line can only belong to the state.
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers) { return false; }
    const double value = numbers->empty() ? 0.0 : numbers->front();

    // Limits and stopping criteria
    if (key == "Budget") { setup.budget = static_cast<int>(value); }
    else if (key == "LoopStagnationCriteria") { setup.loopStagnation = static_cast<int>(value); }
    else if (key == "PctChangeCriteria") { setup.pctChange = value; }
    else if (key == "PopConvCriteria") { setup.popConvergence = value; }

    // Structure of the population and its evolution
    else if (key == "NumComplexes") { setup.numComplexes = static_cast<int>(value); }
    else if (key == "NumPointsPerComplex") { setup.pointsPerComplex = static_cast<int>(value); }
    else if (key == "NumPointsPerSubComplex") { setup.pointsPerSubComplex = static_cast<int>(value); }
    else if (key == "NumEvolutionSteps") { setup.evolutionSteps = static_cast<int>(value); }
    else if (key == "MinNumOfComplexes") { setup.minComplexes = static_cast<int>(value); }
    else if (key == "UseInitialPoint") { setup.useInitialPoint = static_cast<int>(value); }
    else if (key == "RandomSeed") { setup.randomSeed = static_cast<unsigned int>(value); }

    // Bounds and initial point, which hold one value per parameter
    else if (key == "LowerBounds") { setup.lowerBounds = std::move(*numbers); }
    else if (key == "UpperBounds") { setup.upperBounds = std::move(*numbers); }
    else if (key == "InitialPoint") { setup.initialPoint = std::move(*numbers); }

    // The remaining lines are the state of the search
    else { return ReadStateValue(key, values, checkpoint.state); }
    return true;
}

/**************************************************************************************************************************************************************
IsConsistent()

Checks that the sizes of the vectors in a checkpoint agree with each other, so that the search can use them.
**************************************************************************************************************************************************************/
bool IsConsistent(const SceCheckpoint& checkpoint) {

    const SceSetup& setup = checkpoint.setup;
    const SceState& state = checkpoint.state;
    const std::size_t numberOfParameters = setup.parameterNames.size();
    const auto hasWrongSize = [numberOfParameters](const std::vector<double>& point) { return point.size() != numberOfParameters; };

    // The setup needs one value per parameter, and a population that can evolve
    if (numberOfParameters == 0 || hasWrongSize(setup.lowerBounds) || hasWrongSize(setup.upperBounds) || hasWrongSize(setup.initialPoint) ||
        setup.numComplexes < 1 || setup.pointsPerComplex < 2 || setup.pointsPerSubComplex < 2 || setup.pointsPerSubComplex > setup.pointsPerComplex ||
        setup.evolutionSteps < 1 || state.loopObjectives.size() != 20) {
        return false;
    }

    // Nothing has been solved at the start of loop 0, so there is no population yet
    if (checkpoint.loop == 0 && checkpoint.status == SceCheckpointStatus::Pending) { return state.population.empty(); }

    // Otherwise the population must be whole, with one value per parameter in every point. It must hold a point that was generated.
    const int numberOfPoints = static_cast<int>(state.population.size());
    return state.numComplexes >= 1 && state.pointsPerComplex >= 2 && numberOfPoints == state.numComplexes * state.pointsPerComplex &&
           state.missingPoints >= 0 && state.missingPoints < numberOfPoints && !hasWrongSize(state.bestAlternative) &&
           !hasWrongSize(state.standardDeviations) && std::ranges::none_of(state.population, hasWrongSize);
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, has no complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored. A pending or evaluated section
replaces the state and results before it. A results section with the number of an earlier one replaces that section and those after it, which happens if saved
results could not be reused.
**************************************************************************************************************************************************************/
std::optional<SceCheckpoint> SCEUA::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Contents of the file, and the section being read. The latter is discarded if the section is never closed.
    SceCheckpoint checkpoint;                                           // Contents up to the last complete section
    SceCheckpoint scratch;                                              // Pending or evaluated section being read
    SceBatch batch;                                                     // Results section being read

    // State of the reader
    std::string section;                                                // Name of the section the current line belongs to, empty between sections
    int version = 0;                                                    // Version of the file format
    int loop = -1;                                                      // Loop given in the file
    int batchNumber = 0;                                                // Number of the current results section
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
        } else if (key == "Loop" && section.empty()) {
            loop = values.empty() ? -1 : ParseInt(values[0]).value_or(-1);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending" || key == "BeginResults" || key == "BeginEvaluated") {
            section = key.substr(std::string_view("Begin").size());
            batchNumber = values.empty() ? 0 : ParseInt(values[0]).value_or(0);
            scratch = SceCheckpoint{};
            batch = SceBatch{};
            valid = true;

        // End of the pending section, which replaces everything before it
        } else if (key == "EndPending" && section == "Pending") {
            if (!valid) { return std::nullopt; }
            checkpoint = std::move(scratch);
            started = true;
            section.clear();

        // End of a results section, which follows or replaces an earlier one. The analysis can't be complete if it is still solving points.
        } else if (key == "EndResults" && section == "Results") {
            if (!valid || !started || batch.points.empty() || batchNumber < 1 || batchNumber > std::ssize(checkpoint.batches) + 1) { return std::nullopt; }
            checkpoint.batches.resize(batchNumber - 1);
            checkpoint.batches.push_back(std::move(batch));
            if (checkpoint.status == SceCheckpointStatus::Complete) { checkpoint.status = SceCheckpointStatus::Evaluated; }
            section.clear();

        // End of the evaluated section, which replaces the state and the results that led to it
        } else if (key == "EndEvaluated" && section == "Evaluated") {
            if (!valid || !started) { return std::nullopt; }
            checkpoint.state = std::move(scratch.state);
            checkpoint.batches.clear();
            checkpoint.status = SceCheckpointStatus::Evaluated;
            section.clear();

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete" && section.empty()) {
            if (checkpoint.status == SceCheckpointStatus::Evaluated) { checkpoint.status = SceCheckpointStatus::Complete; }

        // Values of the pending and evaluated sections
        } else if (section == "Pending") {
            valid = valid && ReadPendingValue(key, values, scratch);
        } else if (section == "Evaluated") {
            valid = valid && ReadStateValue(key, values, scratch.state);

        // Values of a results section. Each point must have one value per parameter.
        } else if (section == "Results") {
            if (key == "Solves" && !values.empty()) {
                batch.solves = ParseInt(values[0]).value_or(0);
            } else {
                valid = valid && key == "Result" && ReadPoint(values, batch.points, batch.objectives) &&
                        batch.points.back().size() == checkpoint.setup.parameterNames.size();
            }
        }

        // Any other line was left by an interrupted update, and is ignored
    }

    // Identify the checkpoint
    checkpoint.file = path;
    checkpoint.version = version;
    checkpoint.loop = loop;

    // The file must be this version of the format, with a complete and consistent state
    if (version != kCheckpointVersion || !started || !IsConsistent(checkpoint)) { return std::nullopt; }
    return checkpoint;
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the checkpoint of the most recent loop. If that file is incomplete or unreadable, for example because the analysis was interrupted while it was being
written, the checkpoint of the previous loop is used instead. Returns nothing if no usable checkpoint is found.
**************************************************************************************************************************************************************/
std::optional<SceCheckpoint> SCEUA::ReadLatestCheckpoint(void) {

    // Find the checkpoint files and order them from the most recent loop
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, std::ranges::greater{}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    for (const auto& [loop, path] : files) {
        std::optional<SceCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->loop == loop) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which loop was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }

    // No usable checkpoint was found
    return std::nullopt;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output files are started, and the start of loop 0 is checkpointed. The initial point and population are solved by Optimize().
**************************************************************************************************************************************************************/
void SCEUA::StartAnalysis(void) {

    // The initial point may have to be corrected if parameters are extracted from the model
    if (m_pParamGroup->CheckExtraction() == true) {
        m_pParamGroup->ReadParams(m_Setup.initialPoint.data());
    }

    // Start with an empty population of the requested size
    m_State.numComplexes = m_Setup.numComplexes;
    m_State.pointsPerComplex = m_Setup.pointsPerComplex;

    // Start the summary file and checkpoint the start of loop 0
    OpenSceOutput(m_Setup);
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
AddWarmStartNote()

Reports a difference between the previous analysis and the current input file to the console, and keeps it for the ending metrics.
**************************************************************************************************************************************************************/
void SCEUA::AddWarmStartNote(std::string text) {
    std::cout << "Warm start: " << text << std::endl;
    m_WarmStartNotes.push_back(std::move(text));
}

/**************************************************************************************************************************************************************
OpenSceOutput()

Opens the sce.out summary file. A new search starts the file with the setup.

A restored search removes anything written after its checkpoint, since those lines will be written again, and continues from there. The setup is added again if
it has changed, or if the previous file is not available.
**************************************************************************************************************************************************************/
void SCEUA::OpenSceOutput(const SceSetup& setup) {

    // Start a new file, unless there is one to continue
    std::error_code error;
    const std::uintmax_t size = std::filesystem::file_size(kSceOutput, error);
    const std::uintmax_t previousSize = static_cast<std::uintmax_t>(m_State.outputSize);
    const bool continued = m_bResumed && !error && size >= previousSize;

    // Return to the end of the last checkpoint
    if (continued) { std::filesystem::resize_file(kSceOutput, previousSize, error); }
    m_pOut = fopen(kSceOutput, continued ? "a" : "w");

    // The file is written throughout the search, so it must be available
    if (m_pOut == NULL) { StopWithError(std::format("Unable to write to {}", kSceOutput), ERR_FILE_IO); }

    // Describe the setup
    if (!continued || !m_WarmStartNotes.empty()) { WriteSceHeader(setup); }
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- The budget and the stopping criteria take effect immediately.
- Settings that change the points of a loop take effect once an interrupted loop is finished, so that its results can be used. See ApplySetup().
- If the parameter bounds changed, the population is moved inside them and an interrupted loop is started again. See MoveInsideBounds().
The results of an interrupted loop are left in m_RestoredBatches, for EvaluateAlternatives().
**************************************************************************************************************************************************************/
void SCEUA::RestoreCheckpoint(SceCheckpoint checkpoint) {

    std::cout << std::format("Warm start: resuming from {} ({})", checkpoint.file.filename().string(), CheckpointStatusName(checkpoint.status)) << std::endl;

    // The parameters must be the same, in the same order, for the points to have the same meaning
    if (checkpoint.setup.parameterNames != m_Setup.parameterNames) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const bool pending = checkpoint.status == SceCheckpointStatus::Pending; // true if the loop still has to be finished
    const SceSetup& previous = checkpoint.setup;
    SceSetup current = m_Setup;                                         // Setup from the input file

    // Without a seed in the input file, OSTRICH takes one from the clock. Keep the previous one, so that the sequence continues.
    if (!m_bSeedGiven) { current.randomSeed = previous.randomSeed; }

    // Reports a setting if its value changed
    const auto compare = [this](std::string_view name, auto before, auto now, bool wait) {
        if (before != now) {
            AddWarmStartNote(std::format("{} changed from {} to {}{}", name, before, now, wait ? ", starting with the next loop" : ""));
        }
    };

    // Limits and stopping criteria, which are only used between loops
    compare("Budget", previous.budget, current.budget, false);
    compare("LoopStagnationCriteria", previous.loopStagnation, current.loopStagnation, false);
    compare("PctChangeCriteria", previous.pctChange, current.pctChange, false);
    compare("PopConvCriteria", previous.popConvergence, current.popConvergence, false);
    compare("MinNumOfComplexes", previous.minComplexes, current.minComplexes, false);

    // Settings that change the points of a loop. The initial point is only used by loop 0, so a change to it has no effect and is not reported.
    compare("NumComplexes", previous.numComplexes, current.numComplexes, pending);
    compare("NumPointsPerComplex", previous.pointsPerComplex, current.pointsPerComplex, pending);
    compare("NumPointsPerSubComplex", previous.pointsPerSubComplex, current.pointsPerSubComplex, pending);
    compare("NumEvolutionSteps", previous.evolutionSteps, current.evolutionSteps, pending);
    compare("RandomSeed", previous.randomSeed, current.randomSeed, pending);

    // Parameter bounds
    bool boundsChanged = false;                                         // true if any parameter's bounds changed
    for (std::size_t entryParameter = 0; entryParameter < current.parameterNames.size(); entryParameter++) {
        if (current.lowerBounds[entryParameter] != previous.lowerBounds[entryParameter] ||
            current.upperBounds[entryParameter] != previous.upperBounds[entryParameter]) {
            boundsChanged = true;
            AddWarmStartNote(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", current.parameterNames[entryParameter],
                                         previous.lowerBounds[entryParameter], previous.upperBounds[entryParameter],
                                         current.lowerBounds[entryParameter], current.upperBounds[entryParameter]));
        }
    }

    // Start with the settings that the checkpointed loop was using. The others already have their current values.
    m_Setup.numComplexes = previous.numComplexes;
    m_Setup.pointsPerComplex = previous.pointsPerComplex;
    m_Setup.pointsPerSubComplex = previous.pointsPerSubComplex;
    m_Setup.evolutionSteps = previous.evolutionSteps;
    m_Setup.useInitialPoint = previous.useInitialPoint;
    m_Setup.randomSeed = previous.randomSeed;
    m_Setup.initialPoint = previous.initialPoint;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedLoop = checkpoint.loop;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == SceCheckpointStatus::Complete);

    // Loop, population and best solution
    m_Loop = checkpoint.loop;
    m_CurIter = pending ? m_Loop : m_Loop + 1;
    m_State = std::move(checkpoint.state);
    m_BestObjective = m_State.bestObjective;
    m_BestAlternative = m_State.bestAlternative;

    // The best point of an evaluated population comes first
    if (!pending) {
        m_LoopBest = m_State.population.front();
        m_LoopBestObjective = m_State.objectives.front();
    }

    // Results of an interrupted loop, or of a population that was being generated again
    m_RestoredBatches = std::move(checkpoint.batches);
    m_bFirstBatch = true;

    // Continue the random number sequence and the summary file
    RestoreRandomNumbers(m_Setup.randomSeed, m_State.randomNumbers);
    OpenSceOutput(current);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Apply the changes
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (boundsChanged) { MoveInsideBounds(); }

    // Changes to the points of a loop have to wait until the interrupted loop is finished
    if (pending) {
        m_NextSetup = std::move(current);
    } else {
        ApplySetup(current);
    }

    // The loop may have been recorded just before the search stopped. If it was started again, its new result is always recorded. The record of loop 0 is the
    // initial point, which is not repeated.
    m_bCheckRecord = pending && (!boundsChanged || m_Loop == 0);
}

/**************************************************************************************************************************************************************
ApplySetup()

Applies a setup from a changed input file, between two loops. If the size of the population changed, a smaller population keeps the best points, and a larger
population has missing points that PrepareNextLoop() generates.
**************************************************************************************************************************************************************/
void SCEUA::ApplySetup(const SceSetup& setup) {

    // A new seed starts another sequence. The same number of values is skipped, so that points are not repeated if the original seed is used again.
    if (setup.randomSeed != m_Setup.randomSeed) { RestoreRandomNumbers(setup.randomSeed, GetRandomNumberCount()); }

    // The number of complexes may have been reduced by the search, so it is only replaced if the setting changed
    if (setup.numComplexes != m_Setup.numComplexes) { m_State.numComplexes = setup.numComplexes; }
    if (setup.pointsPerComplex != m_Setup.pointsPerComplex) { m_State.pointsPerComplex = setup.pointsPerComplex; }

    // The population is sorted with any missing points last, so points are added or removed at its end
    const int previousSize = static_cast<int>(m_State.population.size());
    const int size = m_State.numComplexes * m_State.pointsPerComplex;
    m_State.missingPoints = (std::max)(0, m_State.missingPoints + size - previousSize);
    m_State.population.resize(size, std::vector<double>(setup.parameterNames.size(), 0.0));
    m_State.objectives.resize(size, INFINITY);

    // The setup from the input file is now in use
    m_Setup = setup;
}

/**************************************************************************************************************************************************************
MoveInsideBounds()

Moves the restored state inside changed parameter bounds. The points that move, and the best solution if it moves, are solved again. The results of an
interrupted loop can't be used to continue it, because its points were placed using the previous bounds, so the loop is started again. The changed state
replaces the state in the checkpoint file.
**************************************************************************************************************************************************************/
void SCEUA::MoveInsideBounds(void) {

    // Returns a copy of a point, moved inside the current bounds
    const auto clampToBounds = [this](std::vector<double> point) {
        for (std::size_t entryParameter = 0; entryParameter < point.size(); entryParameter++) {
            point[entryParameter] = std::clamp(point[entryParameter], m_Setup.lowerBounds[entryParameter], m_Setup.upperBounds[entryParameter]);
        }
        return point;
    };

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Results of an interrupted loop
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (!m_RestoredBatches.empty()) {
        AddWarmStartNote(std::format("Loop {} was started again because the bounds changed", m_Loop));
        DiscardRestoredBatches();
    }

    // A best solution that has to move was never solved at its new position, so it loses its objective
    std::vector<std::vector<double>> movedPoints;                       // Points that have to be solved, without duplicates
    if (!m_BestAlternative.empty() && !IsInsideBounds(m_BestAlternative)) {
        m_BestAlternative = clampToBounds(m_BestAlternative);
        m_BestObjective = INFINITY;
        movedPoints.push_back(m_BestAlternative);
        AddWarmStartNote("The previous best solution is outside the new bounds. It was moved inside them and solved again");
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Population
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Move the points that were generated. Missing points have no position yet.
    std::vector<std::size_t> movedRows;                                 // Rows of the population that moved
    for (std::size_t entryPoint = 0; entryPoint + m_State.missingPoints < m_State.population.size(); entryPoint++) {
        std::vector<double>& point = m_State.population[entryPoint];
        if (IsInsideBounds(point)) { continue; }

        // Points that move to the same position are only solved once
        point = clampToBounds(point);
        movedRows.push_back(entryPoint);
        if (std::ranges::find(movedPoints, point) == movedPoints.end()) { movedPoints.push_back(point); }
    }

    // Solve the points that moved, which count as trials
    if (!movedPoints.empty()) {
        const int solvesBefore = m_NumSolves;
        std::vector<double> objectives(movedPoints.size(), INFINITY);
        ManageSingleObjectiveIterations(movedPoints, 0, m_pParamGroup->GetNumParams(), objectives);
        m_State.solves += m_NumSolves - solvesBefore;
        m_State.evaluations += (int)movedPoints.size();
        m_State.trials += (int)movedPoints.size();

        // Update the population
        for (const std::size_t row : movedRows) {
            m_State.objectives[row] = objectives[std::ranges::find(movedPoints, m_State.population[row]) - movedPoints.begin()];
        }

        // The best solution is now the best of the moved points and the points that did not have to move
        UpdateBest(movedPoints, objectives);
        UpdateBest(m_State.population, m_State.objectives);
        AddWarmStartNote(std::format("{} points outside the new bounds were moved inside them and solved again", movedPoints.size()));
    }

    // Loop 0 starts from the initial point. Every other loop needs a sorted population and its standard deviations, which depend on the bounds.
    m_Setup.initialPoint = clampToBounds(m_Setup.initialPoint);
    if (!m_State.population.empty()) {
        SortPopulation();
        parstt((int)m_State.population.size());
    }

    // Replace the state in the checkpoint file
    WriteCheckpointPending();
    if (m_ResumedStatus != SceCheckpointStatus::Pending) { WriteCheckpointEvaluated(); }
}

/**************************************************************************************************************************************************************
Calibrate()

Solve the Least-Squares minimization problem using SCEUA.
**************************************************************************************************************************************************************/
/*void SCEUA::Calibrate(void)
{ 
   int id;
   char fileName[DEF_STR_SZ];
   FILE * pFile;

   NEW_PRINT("StatsClass", 1);
   m_pStats = new StatsClass(m_pModel);
   MEM_CHECK(m_pStats);
   RegisterStatsPtr(m_pStats);
   
   Optimize();

   //compute statistics (variance and covariance)
   m_pStats->CalcStats();

   id = 0;
   sprintf(fileName, "OstOutput%d.txt", id);

   //write statistics of best parameter set to output file
   pFile = fopen(fileName, "a");   
   m_pStats->WriteStats(pFile);
   fclose(pFile);

   //write statistics of best parameter set to output file
   m_pStats->WriteStats(stdout);
}*/

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using SCEUA.

The search is checkpointed at the start and end of every shuffling loop, and after every evolution step. When warm starting, the previous model solves are
loaded into the cache, the search is restored from the most recent checkpoint, and a loop that was interrupted is completed before the search continues. The
cache is only checked if caching is enabled in the input file; otherwise the points that were being solved are solved again.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void SCEUA::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<SceCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Find the most recent checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable SCE checkpoint ({}) was found in {}. Warm start requires a previous analysis run "
                                      "with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("Checkpoint files from a previous SCE analysis ({}) were found in {}. To resume that analysis, set OstrichWarmStart to "
                                  "yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Write the information to the primary log file. A resumed search continues the previous file.
    if (!m_bWarmStart) {
        WriteSetup2("SCEUA", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
        WriteStartingMetrics();
    }

    // Read the setup, then restore the previous search or start a new one
    scein();
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }

    // Finish the loop that is already started: loop 0 of a new search, or an interrupted loop
    if (!m_bResumed || m_ResumedStatus == SceCheckpointStatus::Pending) {
        const int solvesBefore = m_NumSolves;
        const int pointsBefore = m_State.evaluations;
        if (m_Loop == 0) {
            EvaluateInitialPopulation();
        } else {
            EvolvePopulation();
        }

        // Count the solves needed to finish an interrupted loop, for the ending metrics
        if (m_bResumed) {
            m_ResumedSolves = m_NumSolves - solvesBefore;
            m_ResumedPoints = m_State.evaluations - pointsBefore;
        }
    }

    // Changed settings that had to wait for the interrupted loop take effect now
    if (m_NextSetup) { ApplySetup(*m_NextSetup); }

    // Main loop. Each pass evolves every complex, then shuffles them.
    while (PrepareNextLoop()) {
        m_Loop++;
        WriteCheckpointPending();
        EvolvePopulation();
    }

    // Finish the summary file
    WriteSearchEnd();
    fclose(m_pOut);

    // Mark the final checkpoint as the end of the analysis. A search that was stopped by the user is not finished, and a resumed analysis may already have been
    // complete.
    if (!m_bQuit && !m_bCheckpointComplete) {
        WriteCheckpointComplete();
    }

    // Set the best values into the parameter group so they are reflected in the log/model state
    m_pParamGroup->WriteParams(m_BestAlternative.data());

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();

} /* end Optimize() */

/**************************************************************************************************************************************************************
ApplyParameterCorrections()

Writes a point into the parameter group, applies any parameter corrections, and stores the corrected values back into the point.
**************************************************************************************************************************************************************/
void SCEUA::ApplyParameterCorrections(std::vector<double>& x) {

    m_pParamGroup->WriteParams(x.data());
    PerformParameterCorrections();

    // Read back the values, which may have been corrected
    for (std::size_t entryParameter = 0; entryParameter < x.size(); entryParameter++) {
        x[entryParameter] = m_pParamGroup->GetParamPtr((int)entryParameter)->GetEstimatedValueTransformed();
    }
}

/**************************************************************************************************************************************************************
IsInsideBounds()

Returns true if every value of a point is inside the parameter bounds in use.
**************************************************************************************************************************************************************/
bool SCEUA::IsInsideBounds(const std::vector<double>& x) {
    int ibound;
    chkcst((int)x.size(), x.data(), m_Setup.lowerBounds.data(), m_Setup.upperBounds.data(), &ibound);
    return ibound == 0;
}

/**************************************************************************************************************************************************************
UpdateBest()

Updates the running best solution, if any of the points improves on it.
**************************************************************************************************************************************************************/
void SCEUA::UpdateBest(const std::vector<std::vector<double>>& points, const std::vector<double>& objectives) {

    // Find the best of the points
    double bestObjective;
    int bestIndex;
    GetBestSingleObjective(objectives, bestObjective, bestIndex);

    // Keep it, if improved
    if (bestObjective < m_BestObjective) {
        m_BestObjective = bestObjective;
        m_BestAlternative = points[bestIndex];
    }
}

/**************************************************************************************************************************************************************
MatchesRestoredBatch()

Returns true if the next restored results belong to the points, apart from rounding.
**************************************************************************************************************************************************************/
bool SCEUA::MatchesRestoredBatch(const std::vector<std::vector<double>>& points) {

    const std::vector<std::vector<double>>& restored = m_RestoredBatches.front().points;
    if (restored.size() != points.size()) { return false; }

    // Compare every value, relative to the range of its parameter
    for (std::size_t entryPoint = 0; entryPoint < points.size(); entryPoint++) {
        for (std::size_t entryParameter = 0; entryParameter < points[entryPoint].size(); entryParameter++) {
            const double tolerance = 1e-9 * (m_Setup.upperBounds[entryParameter] - m_Setup.lowerBounds[entryParameter]);
            if (!(fabs(restored[entryPoint][entryParameter] - points[entryPoint][entryParameter]) <= tolerance)) { return false; }
        }
    }
    return true;
}

/**************************************************************************************************************************************************************
DiscardRestoredBatches()

Discards restored results that can't be used to continue the loop. The solves are still counted, and the best of them is kept if it is inside the bounds.
**************************************************************************************************************************************************************/
void SCEUA::DiscardRestoredBatches(void) {

    for (const SceBatch& batch : m_RestoredBatches) {
        // Count the points
        m_State.solves += batch.solves;
        m_State.evaluations += (int)batch.points.size();
        m_State.trials += (int)batch.points.size();

        // Keep the best solution
        for (std::size_t entryPoint = 0; entryPoint < batch.points.size(); entryPoint++) {
            if (IsInsideBounds(batch.points[entryPoint])) { UpdateBest({ batch.points[entryPoint] }, { batch.objectives[entryPoint] }); }
        }
    }
    m_RestoredBatches.clear();
}

/**************************************************************************************************************************************************************
EvaluateAlternatives()

Solves a set of points using the shared work-farming functionality provided by the Algorithm base class, and updates the running best solution. The results are
added to the checkpoint.

If the results were restored from the checkpoint of an interrupted loop, they are used without solving the model. The points should then be the same as those in
the checkpoint. They can differ if the analysis was moved to a computer with a different random number generator. The remaining restored results are then
discarded, and the loop continues with the new points.
**************************************************************************************************************************************************************/
void SCEUA::EvaluateAlternatives(const std::vector<std::vector<double>>& alternatives, std::vector<double>& objectives) {

    m_NumBatches++;
    m_State.evaluations += (int)alternatives.size();

    // Stop using the restored results if the search is no longer following the same steps
    if (!m_RestoredBatches.empty() && !MatchesRestoredBatch(alternatives)) {
        AddWarmStartNote(std::format("Loop {} is not repeating the points in its checkpoint, so {} saved results were not reused", m_Loop,
                                     m_RestoredBatches.size()));
        DiscardRestoredBatches();
    }

    if (!m_RestoredBatches.empty()) {
        // The points were solved before the interruption
        objectives = m_RestoredBatches.front().objectives;
        m_State.solves += m_RestoredBatches.front().solves;
        m_RestoredBatches.erase(m_RestoredBatches.begin());

    } else {
        // Solve the points. This is dispatched across all available MPI workers by the base class.
        const int solvesBefore = m_NumSolves;
        SceBatch batch{ 0, alternatives, std::vector<double>(alternatives.size(), INFINITY) };
        ManageSingleObjectiveIterations(batch.points, 0, m_pParamGroup->GetNumParams(), batch.objectives);

        // Points of an interrupted batch may be in the cache because they were solved before the interruption, so all of them count as solves
        batch.solves = m_bFirstBatch ? (int)alternatives.size() : m_NumSolves - solvesBefore;
        m_bFirstBatch = false;
        m_State.solves += batch.solves;

        // Save the results
        WriteCheckpointResults(batch);
        objectives = std::move(batch.objectives);
    }

    // Update the running best, if improved
    UpdateBest(alternatives, objectives);
}

/**************************************************************************************************************************************************************
EvaluateAlternative()

Solves a single point and updates the running best solution.
**************************************************************************************************************************************************************/
double SCEUA::EvaluateAlternative(const std::vector<double>& x) {

    std::vector<double> objectives;
    EvaluateAlternatives({ x }, objectives);

    return objectives[0];
}

/******************************************************************************
scein()

THIS SUBROUTINE READS THE INPUT VARIABLES FOR
SHUFFLED COMPLEX EVOLUTION METHOD FOR GLOBAL OPTIMIZATION
 -- Version 2.1

ADAPTED FROM FORTRAN CODE WRITTEN BY 
    QINGYUN DUAN - UNIVERSITY OF ARIZONA, APRIL 1992

The variables are read from sce.in into m_Setup. Invalid values are replaced and
the warnings are kept for WriteSceHeader().
******************************************************************************/
void SCEUA::scein(void)
{
   const int nopt = m_pParamGroup->GetNumParams();
   int maxn, kstop, ngs, iseed, npg, nps, nspl, mings, iniflg, iprint;
   double pcento;

   //READ THE SCE CONTROL PARAMETERS
   FILE * pIn  = fopen("sce.in", "r");
   int ideflt = 0;
   char line[160];
   fgets(line, sizeof(line), pIn);
   sscanf(line, "%d %d %lf %d %d %d", &maxn, &kstop, &pcento, &ngs, &iseed, &ideflt);

   if (iseed == 0) iseed = 1969;
   m_Seed = iseed;

   //THE SECOND LINE IS ALWAYS PRESENT, SINCE THE FILE IS WRITTEN BY InitFromFile()
   fgets(line, sizeof(line), pIn);
   sscanf(line, "%d %d %d %d %d %d", &npg, &nps, &nspl, &mings, &iniflg, &iprint);

   //READ THE INITIAL PARAMETER VALUES AND THE PARAMETER BOUNDS
   std::vector<double> a(nopt), bl(nopt), bu(nopt);
   for(int iopt = 0; iopt < nopt; iopt++)
   {
      fgets(line, sizeof(line), pIn);
      sscanf(line,"%lf %lf %lf", &(a[iopt]), &(bl[iopt]), &(bu[iopt]));
   }
   fclose(pIn);

   //CHECK IF THE SCE CONTROL PARAMETERS ARE VALID
   int ierror = 0;
   int iwarn = 0;
   if ((ngs < 1) || (ngs >= 1320))
   {
      m_SetupMessages += std::format("**ERROR** NUMBER OF COMPLEXES IN INITIAL POPULATION ({}) IS NOT A VALID CHOICE\n", ngs);
      ierror = ierror + 1;
   }

   if ((kstop < 0) || (kstop >= 20))
   {
      m_SetupMessages += std::format("**WARNING** THE NUMBER OF SHUFFLING LOOPS IN WHICH THE CRITERION VALUE MUST CHANGE SHOULD BE "
                                     "GREATER THAN 0 AND LESS THAN 10. kstop = {} WAS SPECIFIED. BUT kstop = 5 WILL BE USED INSTEAD.\n", kstop);
      iwarn = iwarn + 1;
      kstop = 5;
   }/* end if() */

   if((mings < 1) || (mings > ngs))
   {
      m_SetupMessages += std::format("**WARNING** THE MINIMUM NUMBER OF COMPLEXES ({}) IS NOT A VALID CHOICE. SET IT TO DEFAULT \n", mings);
      iwarn = iwarn + 1;
      mings = ngs;
   }/* end if() */

   if ((npg < 2) || (npg > 1320/MyMax(ngs,1)))
   {
      m_SetupMessages += std::format("**WARNING** THE NUMBER OF POINTS IN A COMPLEX ({}) IS NOT A VALID CHOICE, SET IT TO DEFAULT\n", npg);
      iwarn = iwarn + 1;
      npg = 2*nopt+1;
   }/* end if() */

   if ((nps < 2) || (nps > npg) || (nps > 50))
   {
      m_SetupMessages += std::format("**WARNING** THE NUMBER OF POINTS IN A SUB-COMPLEX ({}) IS NOT A VALID CHOICE, SET IT TO DEFAULT\n", nps);
      iwarn = iwarn + 1;
      nps = nopt + 1;
   }/* end if() */

   if (nspl < 1)
   {
      m_SetupMessages += std::format("**WARNING** THE NUMBER OF EVOLUTION STEPS TAKEN IN EACH COMPLEX BEFORE SHUFFLING ({}) "
                                     "IS NOT A VALID CHOICE, SET IT TO DEFAULT\n", nspl);
      iwarn = iwarn + 1;
      nspl = npg;
   }/* end if() */

   //CHECK THE TOTAL NUMBER OF POINTS IN INITIAL POPULATION
   if (ngs*npg > 1320)
   {
      m_SetupMessages += std::format("**WARNING** THE NUMBER OF POINTS IN INITIAL POPULATION ({}) EXCEED THE POPULATION LIMIT "
                                     "SET NGS TO 2, AND NPG, NPS AND NSPL TO DEFAULTS\n", ngs*npg);
      iwarn = iwarn + 1;
      ngs = 2;
      npg = 2*nopt + 1;
      nps = nopt + 1;
      nspl = npg;
   } /* end if() */

   //SUMMARIZE THE ERROR AND WARNING MESSAGES
   if (ierror >= 1) m_SetupMessages += std::format("*** TOTAL NUMBER OF ERROR MESSAGES IS {}\n", ierror);
   if (iwarn >= 1) m_SetupMessages += std::format("*** TOTAL NUMBER OF WARNING MESSAGES IS {}\n", iwarn);

   //KEEP THE LIMITS, THE STOPPING CRITERIA, AND THE STRUCTURE OF THE POPULATION
   m_Setup.budget = maxn;
   m_Setup.loopStagnation = kstop;
   m_Setup.pctChange = pcento;
   m_Setup.popConvergence = m_Peps;
   m_Setup.numComplexes = ngs;
   m_Setup.pointsPerComplex = npg;
   m_Setup.pointsPerSubComplex = nps;
   m_Setup.evolutionSteps = nspl;
   m_Setup.minComplexes = mings;
   m_Setup.useInitialPoint = iniflg;

   //KEEP THE SEED THAT IS IN USE, AND THE PARAMETERS
   m_Setup.randomSeed = GetRandomSeed();
   m_Setup.parameterNames = ParameterNames();
   m_Setup.initialPoint = a;
   m_Setup.lowerBounds = bl;
   m_Setup.upperBounds = bu;

   //STOP IF THE SETUP CAN'T BE USED. ADD THE REASON TO sce.out, WHICH MAY HOLD THE RESULTS OF A PREVIOUS SEARCH.
   if (ierror >= 1)
   {
      m_pOut = fopen("sce.out", m_bWarmStart ? "a" : "w");
      WriteSceHeader(m_Setup);
      fprintf(m_pOut, "*** THE OPTIMIZATION SEARCH IS NOT CONDUCTED BECAUSE OF INPUT DATA ERROR ***\n");
      fclose(m_pOut);
      ExitProgram(1);
   }/* end if() */
}/* end scein() */

/******************************************************************************
WriteSceHeader()

PRINTS THE INPUT VARIABLES FOR THE SHUFFLED COMPLEX EVOLUTION METHOD, IN THE
FORMAT OF THE FORTRAN IMPLEMENTATION
******************************************************************************/
void SCEUA::WriteSceHeader(const SceSetup& setup)
{
   //PRINT THE WARNING AND ERROR MESSAGES
   fputs(m_SetupMessages.c_str(), m_pOut);

   //PRINT SHUFFLED COMPLEX EVOLUTION OPTIMIZATION OPTIONS
   fprintf(m_pOut,"\
  SCE CONTROL     MAX TRIALS     REQUIRED IMPROVEMENT     RANDOM\n\
   PARAMETER        ALLOWED      PERCENT    NO. LOOPS      SEED\n\
  -----------     ----------     -------    ---------     ------\n");

   fprintf(m_pOut,"  %-11s     %-10d     %7.2lf    %-9d     %-6d\n\n\n",
           "USER SPEC.", setup.budget, setup.pctChange*100., setup.loopStagnation, m_Seed);

   //PRINT THE STRUCTURE OF THE POPULATION
   fprintf(m_pOut,"\
                  SCE ALGORITHM CONTROL PARAMETERS\n\
                  ================================\n\n\
  NUMBER OF     POINTS PER     POINTS IN      POINTS PER    EVOL. STEPS\n\
  COMPLEXES      COMPLEX      INI. POPUL.     SUB-COMPLX    PER COMPLEX\n\
  ---------     ----------    -----------     ----------    -----------\n");
   fprintf(m_pOut,"  %-9d     %-10d    %-11d     %-10d    %-11d\n\n\n",
           setup.numComplexes, setup.pointsPerComplex, setup.numComplexes*setup.pointsPerComplex, setup.pointsPerSubComplex, setup.evolutionSteps);

   //PRINT WHETHER COMPLEXES CAN BE REMOVED. THE INITIAL POINT IS ALWAYS SOLVED, SO IT IS ALWAYS PRINTED AS INCLUDED.
   fprintf(m_pOut,"\
               COMPLX NO.     MIN COMPLEX     INI. POINT\n\
               REDUCTION      NO. ALLOWED      INCLUDED\n\
               ----------     -----------     ----------\n");
   fprintf(m_pOut,"               %-10s     %-11d     %-10s\n\n\n",
           (setup.minComplexes < setup.numComplexes) ? "YES" : "NO", setup.minComplexes, "YES");

   //PRINT THE PARAMETERS
   fprintf(m_pOut,"\
        INITIAL PARAMETER VALUES AND PARAMETER BOUNDS\n\
        =============================================\n\n\
  PARAMETER     INITIAL VALUE     LOWER BOUND     UPPER BOUND\n\
  ---------     -------------     -----------     -----------\n");
   for(std::size_t i = 0; i < setup.parameterNames.size(); i++)
   {
      //NAMES ARE SHORTENED TO FIT THEIR COLUMN
      fprintf(m_pOut, "  %-9s     %13.3lf     %11.3lf     %11.3lf\n", setup.parameterNames[i].substr(0, 9).c_str(),
              setup.initialPoint[i], setup.lowerBounds[i], setup.upperBounds[i]);
   }/* end for() */
   fprintf(m_pOut,"\n\n");
}/* end WriteSceHeader() */

/******************************************************************************
THE FUNCTIONS BELOW PERFORM THE SEARCH

  SHUFFLED COMPLEX EVOLUTION METHOD FOR GLOBAL OPTIMIZATION
     -- Version 2.1

  by QINGYUN DUAN (adpated to C++ by L. Shawn Matott)
  DEPARTMENT OF HYDROLOGY & WATER RESOURCES
  UNIVERSITY OF ARIZONA, TUCSON, AZ 85721
  (602) 621-9360, email: duan@hwr.arizona.edu

  WRITTEN IN OCTOBER 1990.
  REVISED IN AUGUST 1991
  REVISED IN APRIL 1992

  STATEMENT BY AUTHOR:
  --------------------

     This general purpose global optimization program is developed at
     the Department of Hydrology & Water Resources of the University
     of Arizona.  Further information regarding the SCE-UA method can
     be obtained from Dr. Q. Duan, Dr. S. Sorooshian or Dr. V.K. Gupta
     at the address and phone number listed above.  We request all
     users of this program make proper reference to the paper entitled
     'Effective and Efficient Global Optimization for Conceptual
     Rainfall-runoff Models' by Duan, Q., S. Sorooshian, and V.K. Gupta,
     Water Resources Research, Vol 28(4), pp.1015-1031, 1992.

  The steps of the FORTRAN subroutine sceua() are divided as follows, so that
  the search can be checkpointed and restored between them:
     EvaluateInitialPopulation() = solve the initial point and population
     PrepareNextLoop() = check the stopping criteria, generate the population
         again if it has converged, and reduce the number of complexes
     EvolvePopulation() = evolve each complex, then shuffle the complexes

  The setup is in m_Setup and the state of the search is in m_State. Their
  members give the names of the corresponding FORTRAN variables.

  LIST OF LOCAL VARIABLES
     cx(.,.) = coordinates of points in a complex
     cf(.) = function values of cx(.,.)
     s(.,.) = coordinates of points in the current simplex
     sf(.) = function values of s(.,.)
     lcs(.) = indices locating position of s(.,.) in x(.,.)
     gnrng = normalized geometric mean of parameter ranges
     igs = number of the current complex
******************************************************************************/

/******************************************************************************
EvaluateInitialPopulation()

Performs loop 0. The initial point is solved and recorded, then the initial
population is generated and solved.
******************************************************************************/
void SCEUA::EvaluateInitialPopulation(void)
{
   const int nopt = m_pParamGroup->GetNumParams();
   const int npt = m_Setup.numComplexes * m_Setup.pointsPerComplex;
   const std::vector<double> a = m_Setup.initialPoint;

   fprintf(m_pOut, "\
  ==================================================\n\
  ENTER THE SHUFFLED COMPLEX EVOLUTION GLOBAL SEARCH\n\
  ==================================================\n\n\n");

   //START WITH AN EMPTY POPULATION. POINTS THAT ARE NEVER SOLVED (BUDGET EXHAUSTED) KEEP AN INFINITE FUNCTION VALUE
   m_State.population.assign(npt, std::vector<double>(nopt, 0.0));
   m_State.objectives.assign(npt, INFINITY);
   m_State.missingPoints = npt;

   //COMPUTE THE FUNCTION VALUE OF THE INITIAL POINT   
   m_pParamGroup->WriteParams(m_Setup.initialPoint.data());
   const double fa = EvaluateAlternative(a);

   //RECORD THE INITIAL POINT, UNLESS THIS WAS DONE BEFORE THE SEARCH WAS INTERRUPTED
   m_PctComplete = 100.00*(double)m_State.solves/(double)m_Setup.budget;
   m_pParamGroup->WriteParams(m_Setup.initialPoint.data());
   if (!m_bCheckRecord || !IsIterationRecorded(0))
   {
      WriteRecord2(0, fa, m_PctComplete, m_pObsGroup, m_pObjFunc, m_pParamGroup);
   }
   m_bCheckRecord = false;
   m_CurIter = 1;

   //PRINT THE INITIAL POINT AND ITS CRITERION VALUE
   fprintf(m_pOut, "\
*** PRINT THE INITIAL POINT AND ITS CRITERION VALUE ***\n\n\
 CRITERION    ");
   for(const std::string & name : m_Setup.parameterNames)
   {
      fprintf(m_pOut, "%-9s    ", name.substr(0, 9).c_str());
   }
   fprintf(m_pOut, "\n  %8.0lf     ", fa);
   for(const double value : a)
   {
      fprintf(m_pOut, "%5.3lf     ", value);
   }
   fprintf(m_pOut, "\n\n\n");

   //THE FIRST POINT OF THE POPULATION IS THE INITIAL POINT, IF REQUESTED
   WriteInnerEval2(WRITE_SCE, npt, '.');
   WriteInnerEval2(1, npt, '.');
   m_State.trials = 1;
   if (m_Setup.useInitialPoint == 1)
   {
      m_State.population[0] = a;
      m_State.objectives[0] = fa;
      GeneratePoints(1, {});
   }/* end if() */
   //ELSE, GENERATE A POINT RANDOMLY AND SOLVE IT TOGETHER WITH THE REST OF THE INITIAL POPULATION
   else
   {
      getpnt(1, m_State.population[0], std::vector<double>(nopt, 1.0), m_Setup.lowerBounds);
      ApplyParameterCorrections(m_State.population[0]);
      GeneratePoints(1, {0});

      //USE INITIAL POINT IF IT'S BETTER THAN THE RANDOMLY GENERATED ONE
      if(fa < m_State.objectives[0])
      {
         fprintf(m_pOut, "THE INITIAL POINT IS BETTER THAN THE RANDOM STARTING POINT. USING IT INSTEAD.");
         m_State.population[0] = a;
         m_State.objectives[0] = fa;
      }
   }

   FinishPopulation();
}/* end EvaluateInitialPopulation() */

/******************************************************************************
GeneratePoints()

GENERATE RANDOM POINTS DISTRIBUTED UNIFORMLY IN THE PARAMETER SPACE, AND COMPUTE
THE CORRESPONDING FUNCTION VALUES. THE POINTS ARE INDEPENDENT, SO THEY ARE SOLVED
TOGETHER ACROSS THE WORKERS

firstRow = first row of the population to generate. The rows after it are also
           generated, until the budget is reached.
rows = rows that were generated before the call and still have to be solved
******************************************************************************/
void SCEUA::GeneratePoints(int firstRow, std::vector<int> rows)
{
   const int npt = (int)m_State.population.size();
   const std::vector<double> unit(m_Setup.parameterNames.size(), 1.0);

   //GENERATE THE POINTS
   int numGenerated = firstRow;
   for(int i = firstRow; i < npt; i++)
   {
      getpnt(1, m_State.population[i], unit, m_Setup.lowerBounds);
      ApplyParameterCorrections(m_State.population[i]);
      WriteInnerEval2(i+1, npt, '.');
      rows.push_back(i);
      numGenerated = i + 1;

      //EACH POINT IS A TRIAL
      m_State.trials++;
      if (m_State.trials >= m_Setup.budget) break;
   }/* end for() */

   //THE ROWS AFTER THE LAST POINT ARE STILL MISSING, UNLESS THEY HOLD POINTS OF AN EARLIER POPULATION
   m_State.missingPoints = (std::min)(m_State.missingPoints, npt - numGenerated);

   //SOLVE THE POINTS TOGETHER
   std::vector<std::vector<double>> batch;
   for(const int row : rows)
   {
      batch.push_back(m_State.population[row]);
   }
   std::vector<double> batchObjectives;
   EvaluateAlternatives(batch, batchObjectives);

   //STORE THE FUNCTION VALUES
   for(std::size_t i = 0; i < rows.size(); i++)
   {
      m_State.objectives[rows[i]] = batchObjectives[i];
   }
}/* end GeneratePoints() */

/******************************************************************************
FinishPopulation()

Sorts and reports a population that was just generated, then checkpoints it.
******************************************************************************/
void SCEUA::FinishPopulation(void)
{
   WriteInnerEval2(WRITE_ENDED, (int)m_State.population.size(), '.');

   //ARRANGE THE POINTS IN ORDER OF INCREASING FUNCTION VALUE
   SortPopulation();

   //PRINT THE RESULTS FOR THE INITIAL POPULATION
   fprintf(m_pOut,"**** PRINT THE RESULTS OF THE SCE SEARCH ***\n\n");
   WriteSummaryHeader();
   WriteLoopSummary();

   //THE STOPPING CRITERIA THAT COMPARE LOOPS DON'T APPLY UNTIL THE POPULATION HAS EVOLVED
   m_State.newPopulation = true;
   WriteCheckpointEvaluated();
}/* end FinishPopulation() */

/******************************************************************************
SortPopulation()

Arranges the points of the population in order of increasing function value, and
records its best and worst points.
******************************************************************************/
void SCEUA::SortPopulation(void)
{
   sort((int)m_State.population.size(), m_State.population, m_State.objectives);

   //RECORD THE BEST AND WORST POINTS
   m_LoopBest = m_State.population.front();
   m_LoopBestObjective = m_State.objectives.front();
   m_LoopWorstObjective = m_State.objectives.back();
}/* end SortPopulation() */

/******************************************************************************
WriteSummaryHeader()

Writes the column names of the population summary to sce.out.
******************************************************************************/
void SCEUA::WriteSummaryHeader(void)
{
   fprintf(m_pOut," LOOP TRIALS COMPLXS  BEST F   WORST F   PAR RNG         ");
   for(const std::string & name : m_Setup.parameterNames)
   {
      fprintf(m_pOut,"%-9s ", name.substr(0, 9).c_str());
   }
   fprintf(m_pOut,"\n");
}/* end WriteSummaryHeader() */

/******************************************************************************
WriteLoopSummary()

Writes the summary of the population to sce.out. The standard deviations of the
population, which are needed by the next loop, are computed with it.
******************************************************************************/
void SCEUA::WriteLoopSummary(void)
{
   //COMPUTE THE PARAMETER RANGE
   const double gnrng = parstt((int)m_State.population.size());

   //PRINT THE RESULTS FOR CURRENT POPULATION
   fprintf(m_pOut," %4d %6d %7d  %6.2lf  %9.3E  %8.3lf      ",
           m_Loop, m_State.trials, m_State.numComplexes, m_LoopBestObjective, m_LoopWorstObjective, gnrng);
   for(const double value : m_LoopBest)
   {
      fprintf(m_pOut,"%6.3lf    ", value);
   }
   fprintf(m_pOut,"\n");
}/* end WriteLoopSummary() */

/******************************************************************************
WriteSearchEnd()

PRINT THE FINAL PARAMETER ESTIMATE AND ITS FUNCTION VALUE
******************************************************************************/
void SCEUA::WriteSearchEnd(void)
{
   fprintf(m_pOut, "\
*** PRINT THE FINAL PARAMETER ESTIMATE AND ITS CRITERION VALUE ***\n\n\
 CRITERION        ");
   for(const std::string & name : m_Setup.parameterNames)
   {
      fprintf(m_pOut,"%-9s ", name.substr(0, 9).c_str());
   }

   //PRINT THE BEST POINT OF THE LAST LOOP
   fprintf(m_pOut,"\n%6.3lf    ", m_LoopBestObjective);
   for(const double value : m_LoopBest)
   {
      fprintf(m_pOut,"%6.3lf    ", value);
   }
   fprintf(m_pOut,"\n");
}/* end WriteSearchEnd() */

/******************************************************************************
PrepareNextLoop()

Checks the stopping criteria using the state at the end of the last loop, and
returns false if the search has ended. If the population has converged, it is
generated again and checked again. The number of complexes is then reduced, if
more than the minimum are left.

A restored search repeats these steps from the evaluated state in the checkpoint,
using the current settings. Raising a limit therefore continues a finished search.
******************************************************************************/
bool SCEUA::PrepareNextLoop(void)
{
   //PRINTS THE REASON IF THE BUDGET ENDS THE SEARCH
   const auto writeBudgetEnd = [this]()
   {
      fprintf(m_pOut, "\
*** OPTIMIZATION SEARCH TERMINATED BECAUSE THE\n\
    LIMIT ON THE MAXIMUM NUMBER OF TRIALS (%d)\n\
    WAS EXCEEDED.  SEARCH WAS STOPPED AT %d SUB-COMPLEX\n\
    OF COMPLEX %d IN SHUFFLING LOOP %d ***\n\n",
              m_Setup.budget, m_State.lastStep, m_State.lastComplex, m_Loop);
   };

   for(bool ready = false; !ready;)
   {
      //TEST IF MAXIMUM NUMBER OF FUNCTION EVALUATIONS EXCEEDED
      if (m_State.trials >= m_Setup.budget)
      {
         writeBudgetEnd();
         return false;
      }

      //COMPUTE THE COUNT ON SUCCESSIVE LOOPS W/O FUNCTION IMPROVEMENT
      if (!m_State.newPopulation)
      {
         std::vector<double> & criter = m_State.loopObjectives;
         const int kstop = m_Setup.loopStagnation;
         criter[19] = m_LoopBestObjective;
         if (m_Loop >= (kstop+1))
         {
            const double denomi = fabs(criter[19-kstop] + criter[19]) / 2.0;
            const double timeou = fabs(criter[19-kstop] - criter[19]) / denomi;
            if (timeou < m_Setup.pctChange)
            {
               fprintf(m_pOut, "\
*** OPTIMIZATION TERMINATED BECAUSE THE CRITERION\n\
    VALUE HAS NOT CHANGED %5.2lf PERCENT IN %d\n\
    SHUFFLING LOOPS ***\n\n", m_Setup.pctChange*100.0, kstop);
               return false;
            }
         }

         //MAKE ROOM FOR THE NEXT LOOP
         for(int l = 0; l < 19; l++)
         {
            criter[l] = criter[l+1];
         }
      }/* end if() */

      //TEST THE POPULATION FOR PARAMETER CONVERGENCE. MISSING POINTS HAVE NO POSITION YET.
      const int numSolved = (int)m_State.population.size() - m_State.missingPoints;
      const double gnrng = parstt(numSolved);
      if (gnrng <= m_Setup.popConvergence)
      {
         //GENERATE THE POPULATION AGAIN, EXCEPT FOR THE BEST POINT
         fprintf(m_pOut, "\
 *** OPTIMIZATION RESTARTED BECAUSE THE POPULATION HAS\n\
     CONVERGED INTO %5.2lf PERCENT OF THE FEASIBLE SPACE ***\n\n",
                 gnrng*100.0);
         GeneratePoints(1, {});
         FinishPopulation();
      }
      else if (m_State.missingPoints > 0)
      {
         //GENERATE THE MISSING POINTS. THIS ONLY HAPPENS IF A WARM START RAISED THE BUDGET OR THE SIZE OF THE POPULATION.
         GeneratePoints(numSolved, {});
         FinishPopulation();
      }
      else
      {
         ready = true;
      }
   }/* end for() */

   //NONE OF THE STOPPING CRITERIA IS SATISFIED, CONTINUE SEARCH. RESULTS THAT WERE RESTORED FOR A NEW POPULATION ARE NOT NEEDED.
   DiscardRestoredBatches();

   //CHECK FOR COMPLEX NUMBER REDUCTION
   if (!m_State.newPopulation && m_State.numComplexes > m_Setup.minComplexes)
   {
      const int ngs2 = m_State.numComplexes;
      comp(ngs2 - 1, ngs2, m_State.pointsPerComplex);
      m_State.numComplexes = ngs2 - 1;
   } //end if

   //STOP IF REQUESTED BY THE USER
   if (IsQuit() == true)
   {
      m_bQuit = true;
      return false;
   }

   //STOP IF THE MODEL SOLVES HAVE USED THE BUDGET
   if (m_State.solves >= m_Setup.budget)
   {
      writeBudgetEnd();
      return false;
   }
   return true;
}/* end PrepareNextLoop() */

/******************************************************************************
EvolvePopulation()

Performs the current shuffling loop. Each complex is evolved, then the complexes
are shuffled by sorting the population. The loop is recorded and checkpointed.
******************************************************************************/
void SCEUA::EvolvePopulation(void)
{
   //BEGIN LOOP ON COMPLEXES
   int igs;
   for(igs = 1; igs <= m_State.numComplexes; igs++)
   {
      EvolveComplex(igs);
      if (m_State.trials >= m_Setup.budget) break;
      //END LOOP ON COMPLEXES
   } /* end for() */
   m_State.lastComplex = igs;

   //RESULTS THAT WERE RESTORED BUT NOT NEEDED, BECAUSE THE BUDGET WAS LOWERED
   DiscardRestoredBatches();

   //RE-SORT THE POINTS
   SortPopulation();
   m_State.newPopulation = false;

   //RECORD THE LOOP, UNLESS THIS WAS DONE BEFORE THE SEARCH WAS INTERRUPTED
   m_pParamGroup->WriteParams(m_LoopBest.data());
   const int nleft = m_Setup.budget - m_State.solves;
   m_PctComplete = 100.00*(1.00-(double)nleft/(double)m_Setup.budget);
   if (!m_bCheckRecord || !IsIterationRecorded(m_Loop))
   {
      WriteRecord2(m_Loop, m_LoopBestObjective, m_PctComplete, m_pObsGroup, m_pObjFunc, m_pParamGroup);
   }
   m_bCheckRecord = false;
   m_CurIter = m_Loop + 1;

   //PRINT THE RESULTS FOR CURRENT POPULATION, WITH THE COLUMN NAMES EVERY FIVE LOOPS
   if((m_Loop%5) == 0) WriteSummaryHeader();
   WriteLoopSummary();
   WriteCheckpointEvaluated();
}/* end EvolvePopulation() */

/******************************************************************************
EvolveComplex()

Evolves one complex of the population. Each evolution step selects a sub-complex
at random, and tries to replace its worst point.
******************************************************************************/
void SCEUA::EvolveComplex(int igs)
{
   const int ngs1 = m_State.numComplexes;
   const int npg = m_State.pointsPerComplex;
   const int nps = m_Setup.pointsPerSubComplex;

   //ASSIGN POINTS INTO COMPLEXES
   std::vector<std::vector<double>> cx(npg);
   std::vector<double> cf(npg);
   for(int k1 = 0; k1 < npg; k1++)
   {
      const int k2 = k1 * ngs1 + igs - 1;
      cx[k1] = m_State.population[k2];
      cf[k1] = m_State.objectives[k2];
   } //end for()

   //PICKS A POINT OF THE COMPLEX, ACCORDING TO A LINEAR PROBABILITY DISTRIBUTION THAT FAVORS THE BEST POINTS
   const auto pickPoint = [npg]()
   {
      const double myrand = UniformRandom();
      const int lpos = (int)(npg + 0.5 - sqrt(pow((npg+0.5),2.00) - npg*(npg+1.00)*myrand));
      return (lpos >= npg) ? npg-1 : lpos;
   };

   //BEGIN INNER LOOP - RANDOM SELECTION OF SUB-COMPLEXES ---------------
   int tmp = 0;
   int loop;
   WriteInnerEval2(WRITE_SCE, m_NumEvoSteps, '.');
   for(loop = 0; loop < m_Setup.evolutionSteps; loop++)
   {
      //CHOOSE A SUB-COMPLEX (nps POINTS)
      std::vector<int> lcs;
      if (nps == npg)
      {
         //THE SUB-COMPLEX IS THE WHOLE COMPLEX
         for(int k = 0; k < nps; k++)
         {
            lcs.push_back(k);
         } // end do
      } // end if
      else
      {
         //PICK POINTS UNTIL THERE ARE ENOUGH DIFFERENT ONES
         while((int)lcs.size() < nps)
         {
            const int lpos = pickPoint();
            if (std::ranges::find(lcs, lpos) == lcs.end()) lcs.push_back(lpos);
         } // end do

         //ARRANGE THE SUB-COMPLEX IN ORDER OF INCEASING FUNCTION VALUE
         sort(nps,lcs);
      } // end else

      //CREATE THE SUB-COMPLEX ARRAYS
      std::vector<std::vector<double>> s(nps);
      std::vector<double> sf(nps);
      for(int k = 0; k < nps; k++)
      {
         s[k] = cx[lcs[k]];
         sf[k] = cf[lcs[k]];
      } // end do

      //USE THE SUB-COMPLEX TO GENERATE NEW POINT(S)
      cce(s, sf, &tmp);

      //REPLACE THE NEW SUB-COMPLEX INTO THE COMPLEX
      for(int k = 0; k < nps; k++)
      {
         cx[lcs[k]] = s[k];
         cf[lcs[k]] = sf[k];
      } //end do

      //SORT THE POINTS
      sort(npg,cx,cf);

      //IF MAXIMUM NUMBER OF RUNS EXCEEDED, BREAK OUT OF THE LOOP
      if (m_State.trials >= m_Setup.budget) break;
      //END OF INNER LOOP ------------
   } /* end for() */

   WriteInnerEval2(WRITE_ENDED, m_NumEvoSteps, '.');
   m_State.lastStep = loop;
   m_State.trials += tmp;

   //REPLACE THE NEW COMPLEX INTO THE POPULATION
   for(int k1 = 0; k1 < npg; k1++)
   {
      const int k2 = k1 * ngs1 + igs - 1;
      m_State.population[k2] = cx[k1];
      m_State.objectives[k2] = cf[k1];
   } // end do
}/* end EvolveComplex() */

/******************************************************************************
cce()

ALGORITHM TO GENERATE A NEW POINT(S) FROM A SUB-COMPLEX
******************************************************************************/
void SCEUA::cce
(
   std::vector<std::vector<double>> & s,
   std::vector<double> & sf,
   int * icall
)
{
   /* ----------------------------------------------------
   LIST OF LOCAL VARIABLES
      sb(.) = the best point of the simplex
      sw(.) = the worst point of the simplex
      fw = function value of the worst point
      ce(.) = the centroid of the simplex excluding wo
      snew(.) = new point generated from the simplex
   ----------------------------------------------------- */
   const int n = (int)s.size();
   const int m = (int)s[0].size();
   const int maxn = m_Setup.budget;
   const double alpha = 1.0;
   const double beta = 0.5;

   /* ---------------------------------------------------
   IDENTIFY THE WORST POINT wo OF THE SUB-COMPLEX s
   COMPUTE THE CENTROID ce OF THE REMAINING POINTS
   IDENTIFY THE WORST FUNCTION VALUE fw
   --------------------------------------------------- */
   const std::vector<double> sb = s[0];
   const std::vector<double> sw = s[n-1];
   const double fw = sf[n-1];
   std::vector<double> ce(m, 0.0);
   for(int j = 0; j < m; j++)
   {
      for(int i = 0; i < n-1; i++)
      {
         ce[j] = ce[j] + s[i][j]; 
      } //end do
      ce[j] = ce[j]/(double)(n-1);
   } //end do

   //COMPUTES THE FUNCTION VALUE OF A NEW POINT
   const auto solve = [this, icall](std::vector<double> & point)
   {
      WriteInnerEval2(*icall+1, m_NumEvoSteps, '.');
      ApplyParameterCorrections(point);
      *icall = *icall + 1;
      return EvaluateAlternative(point);
   };

   //COMPUTE THE NEW POINT snew
   //FIRST TRY A REFLECTION STEP
   std::vector<double> snew(m);
   for(int j = 0; j < m; j++)
   {
      snew[j] = ce[j] + alpha * (ce[j] - sw[j]);
   } //end do

   /* ------------------------------------------------------------------
   snew IS OUTSIDE THE BOUND,
   CHOOSE A POINT AT RANDOM WITHIN FEASIBLE REGION ACCORDING TO
   A NORMAL DISTRIBUTION WITH BEST POINT OF THE SUB-COMPLEX
   AS MEAN AND STANDARD DEVIATION OF THE POPULATION AS STD
   ------------------------------------------------------------------ */
   if (!IsInsideBounds(snew)) getpnt(2, snew, m_State.standardDeviations, sb);
   double fnew = solve(snew);

   //IF fnew IS GREATER THAN THE WORST FUNCTION VALUE fw, TRY A CONTRACTION STEP
   if (!(fnew <= fw))
   {
      if (*icall >= maxn) return;
      for(int j = 0; j < m; j++)
      {
         snew[j] = ce[j] - beta * (ce[j] - sw[j]);
      } //end do
      fnew = solve(snew);
   }

   /* ---------------------------------------------------------------------
   IF BOTH REFLECTION AND CONTRACTION FAIL, CHOOSE ANOTHER POINT
   ACCORDING TO A NORMAL DISTRIBUTION WITH BEST POINT OF THE SUB-COMPLEX
   AS MEAN AND STANDARD DEVIATION OF THE POPULATION AS STD
   --------------------------------------------------------------------- */
   if (!(fnew <= fw))
   {
      if (*icall >= maxn) return;
      getpnt(2, snew, m_State.standardDeviations, sb);
      fnew = solve(snew);
   }

   //REPLACE THE WORST POINT BY THE NEW POINT
   s[n-1] = snew;
   sf[n-1] = fnew;
} /* end cce() */

/******************************************************************************
getpnt()

This subroutine generates a new point within feasible region

x(.) = new point
xi(.) = focal point
std(.) = standard deviation of probability distribution
idist = probability flag
      = 1 - uniform distribution
      = 2 - Gaussian distribution
******************************************************************************/
void SCEUA::getpnt
(
   int idist,
   std::vector<double> & x,
   const std::vector<double> & std,
   const std::vector<double> & xi
)
{
   const std::vector<double> & bl = m_Setup.lowerBounds;
   const std::vector<double> & bu = m_Setup.upperBounds;

   //Values are logged to getpnt.txt, unless they were logged before the search was interrupted
   FILE * pFile = m_RestoredBatches.empty() ? fopen("getpnt.txt", "a+") : NULL;

   for(std::size_t j = 0; j < x.size(); j++)
   {
      //Generate values until one satisfies the explicit constraints
      int ibound = 1;
      while (ibound >= 1)
      {
         const double myrand = (idist == 1) ? UniformRandom() : GaussRandom();
         x[j] = xi[j] + std[j] * myrand * (bu[j] - bl[j]);

         //Log the value
         if (pFile != NULL)
         {
            const int k = (int)j + 1;
            fprintf(pFile, "%d\tx[%d]:%E\txi[%d]:%e\tstd[%d]:%E\tmyrand : %E\tbu[%d]:%E\tbl[%d]:%E\n",
                           m_NumSolves, k, x[j], k, xi[j], k, std[j], myrand, k, bu[j], k, bl[j]);
         }
         chkcst(1, &x[j], &bl[j], &bu[j], &ibound);
      }
   } //end do

   if (pFile != NULL) fclose(pFile);
}/* end getpnt() */

/******************************************************************************
parstt()

COMPUTES THE PARAMETER RANGE AND STANDARD DEVIATIONS OF THE FIRST npt POINTS OF
THE POPULATION. THE STANDARD DEVIATIONS ARE STORED IN THE STATE, AND THE
NORMALIZED GEOMETRIC MEAN OF THE PARAMETER RANGES IS RETURNED
******************************************************************************/
double SCEUA::parstt(int npt)
{
   const double delta = 1.0e-20;
   const int nopt = (int)m_Setup.parameterNames.size();
   const std::vector<std::vector<double>> & x = m_State.population;
   std::vector<double> & xnstd = m_State.standardDeviations;
   xnstd.assign(nopt, 0.0);

   //COMPUTE MAXIMUM, MINIMUM AND STANDARD DEVIATION OF PARAMETER VALUES
   double gsum = 0.0;
   for(int k = 0; k < nopt; k++)
   {
      const double bound = m_Setup.upperBounds[k] - m_Setup.lowerBounds[k];
      double xmax = -1.0E+20;
      double xmin = 1.0E+20;
      double xsum1 = 0.0;
      double xsum2 = 0.0;

      for(int i = 0; i < npt; i++)
      {
         xmax = MyMax(x[i][k], xmax);
         xmin = MyMin(x[i][k], xmin);
         xsum1 = xsum1 + x[i][k]; 
         xsum2 = xsum2 + x[i][k]*x[i][k];
      } //end do

      //STANDARD DEVIATION, AS A FRACTION OF THE PARAMETER BOUNDS
      const double xmean = xsum1/(double)npt;
      xnstd[k] = (xsum2 / (double)npt - xmean*xmean);
      if (xnstd[k] <= delta) xnstd[k] = delta; 
      xnstd[k] = sqrt(xnstd[k]);
      xnstd[k] = xnstd[k] / bound;

      gsum = gsum + log(delta + (xmax-xmin)/bound);
   } //end do

   return exp(gsum/(double)nopt);
}/* end parstt() */

/******************************************************************************
comp()

THIS SUBROUTINE REDUCES THE POPULATION FROM ngs2 COMPLEXES TO ngs1 COMPLEXES,
WITH npg POINTS IN EACH COMPLEX
******************************************************************************/
void SCEUA::comp(int ngs1, int ngs2, int npg)
{
   std::vector<std::vector<double>> & a = m_State.population;
   std::vector<double> & af = m_State.objectives;
   std::vector<std::vector<double>> b(npg);
   std::vector<double> bf(npg);

   //COPY THE POINTS OF THE FIRST ngs1 COMPLEXES
   for(int igs = 1; igs <= ngs1; igs++)
   {
      for(int ipg = 1; ipg <= npg; ipg++)
      {
         const int k1 = (ipg-1)*ngs2 + igs;
         int k2 = (ipg-1)*ngs1 + igs;
         while(k2 > npg) k2 -= npg;
         b[k2-1] = a[k1-1];
         bf[k2-1] = af[k1-1];
      } //end do
   } //end do

   //REPLACE THE POPULATION
   const int npt = ngs1 * npg;
   a.resize(npt);
   af.resize(npt);
   for(int j = 0; j < npt; j++)
   {
      a[j] = b[j % npg];
      af[j] = bf[j % npg];
   } //end do
} /* end comp() */

/******************************************************************************
sort()

Sort a complex of parameter sets in ascending order of cost function.
******************************************************************************/
void SCEUA::sort
(
   int n,
   std::vector<std::vector<double>> & rb,
   std::vector<double> & ra
)
{
   //n = number of paramter sets
   //rb = list of parameter sets
   //ra = list of costs

   for(int p = 0; p < n; p++)
   {
      for(int i = p + 1; i < n; i++)
      {
         //swap if ith entry is better than the current pth, keeping each cost with its parameter set
         if(ra[i] < ra[p])
         {
            std::swap(ra[i], ra[p]);
            std::swap(rb[i], rb[p]);
         }/* end if() */
      }/* end for() */
   }/* end for() */
} /* end sort() */

/******************************************************************************
sort()

Sort a list of integers in ascending order.
******************************************************************************/
void SCEUA::sort
(
   int n,
   std::vector<int> & ra
)
{
   for(int p = 0; p < n; p++)
   {
      for(int i = p + 1; i < n; i++)
      {
         //swap if ith entry is smaller than the current pth
         if(ra[i] < ra[p])
         {
            std::swap(ra[i], ra[p]);
         }/* end if() */
      }/* end for() */
   }/* end for() */
} /* end sort() */

/******************************************************************************
chkcst()

     This subroutine check if the trial point satisfies all
     constraints.

     ibound - violation indicator
            = -1 initial value
            = 0  no violation
            = 1  violation
     nopt = number of optimizing variables
     ii = the ii'th variable of the arrays x, bl, and bu
******************************************************************************/
void SCEUA::chkcst
(
   int nopt,
   const double * x,
   const double * bl,
   const double * bu,
   int * ibound
)
{
   *ibound = -1;

   //Check if explicit constraints are violated
   for(int ii=1; ii<=nopt; ii++)
   {
      if ((x[ii-1] < bl[ii-1]) || (x[ii-1] > bu[ii-1])) goto label10;
   }
   if (nopt == 1) goto label9;


//     Check if implicit constraints are violated
//     (no implicit constraints for this function)
//
//     No constraints are violated
//      
label9:    *ibound = 0;
      return;

//    At least one of the constraints are violated
label10:   *ibound = 1;
      return;
}/* end chkcst() */

/******************************************************************************
InitFromFile()

Read configuration information from the given filename, then write the 
configuration info. to the file "sce.in" (maintains compatibility with SCE
fortran implementation).
******************************************************************************/
void SCEUA::InitFromFile(IroncladString pFileName)
{
   FILE * pFile;
   int i;
   char * line;
   char tmp[DEF_STR_SZ], tmp2[DEF_STR_SZ];

   //assign defaults
   m_np = m_pParamGroup->GetNumParams();
   m_Budget = 10000; //MAXN
   m_Kstop = 5; //KSTOP
   m_Pcento = 0.01; //PCENTO
   m_Peps = 1.0E-3; //peps
   m_NumComplexes = (int)(sqrt((double)m_np)); //NGS
   m_Seed = 1969; //ISEED
   m_UserConfig = 1; //IDEFLT
   m_PtsPerComplex = 2*m_np + 1; //NPG
   m_PtsPerSubComplex = m_np+1; //NPS
   m_NumEvoSteps = m_PtsPerComplex; //NSPL
   m_MinComplexes = m_NumComplexes; //MINGS
   m_UseInitPt = 1; //INIFLG
   m_OutputMode = 2; //IPRINT
   m_bUseInitPt = false; //INIFLG

   //allocate initial parameter configuration
   ParameterGroup * pGroup = m_pParamGroup;
   m_np = pGroup->GetNumParams();
   NEW_PRINT("double", m_np);
   m_pParams = new double[m_np];
   MEM_CHECK(m_pParams);

   NEW_PRINT("double", m_np);
   m_pLower = new double[m_np];
   MEM_CHECK(m_pParams);

   NEW_PRINT("double", m_np);
   m_pUpper = new double[m_np];
   MEM_CHECK(m_pParams);

   for(i = 0; i < m_np; i++)
   {
      m_pParams[i] = pGroup->GetParamPtr(i)->GetEstimatedValueTransformed();
      m_pLower[i] = pGroup->GetParamPtr(i)->GetLowerBoundTransformed();
      m_pUpper[i] = pGroup->GetParamPtr(i)->GetUpperBoundTransformed();
   }/* end for() */

   //read in SCEUA configuration
   pFile = fopen(pFileName, "r");
   if(pFile == NULL) 
   {
      //couldn't open file, use defaults and log the error.
      LogError(ERR_FILE_IO, "Couldn't open SCEUA config. file. Using Defaults");      
      return;
   }/* end if() */   

   if(CheckToken(pFile, "RandomSeed", GetInFileName()) == true)
   {
      fclose(pFile);
      m_bSeedGiven = true;
      m_Seed = GetRandomSeed();
      pFile = fopen(pFileName, "r");
   }
   rewind(pFile);

   //make sure correct tokens are present
   if(CheckToken(pFile, "BeginSCEUA", pFileName) == true)
   {
      FindToken(pFile, "EndSCEUA", pFileName);
      rewind(pFile);

      FindToken(pFile, "BeginSCEUA", pFileName);
      line = GetNxtDataLine(pFile, pFileName);
      while(strstr(line, "EndSCEUA") == NULL)
      {         
         if(strstr(line, "Budget") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_Budget); 
            if(m_Budget < 100)
            {
               LogError(ERR_FILE_IO, "Invalid SCEUA budget. Defaulting to 100.");
               m_Budget = 100;
            }
         }/*end if() */
         else if(strstr(line, "LoopStagnationCriteria") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_Kstop); 
         }
         else if(strstr(line, "PctChangeCriteria") != NULL)
         {
            sscanf(line, "%s %lf", tmp, &m_Pcento); 
         }
         else if(strstr(line, "PopConvCriteria") != NULL)
         {
            sscanf(line, "%s %lf", tmp, &m_Peps); 
         }          
         else if(strstr(line, "NumComplexes") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_NumComplexes); 
         }
         else if(strstr(line, "NumPointsPerComplex") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_PtsPerComplex); 
         }
         else if(strstr(line, "NumPointsPerSubComplex") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_PtsPerSubComplex); 
         }
         else if(strstr(line, "NumEvolutionSteps") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_NumEvoSteps); 
         }
         else if(strstr(line, "MinNumOfComplexes") != NULL)
         {
            sscanf(line, "%s %d", tmp, &m_MinComplexes); 
         }
         else if(strstr(line, "UseInitialPoint") != NULL)
         {
            sscanf(line, "%s %s", tmp, tmp2); 
            MyStrLwr(tmp2);
            if(strcmp(tmp2, "yes") == 0) m_bUseInitPt = true;
         }

         else
         {
            sprintf(tmp, "Unknown token: %s", line);
            LogError(ERR_FILE_IO, tmp);
         }/* end else() */
         line = GetNxtDataLine(pFile, pFileName);
      } /* end while() */
   }/* end if() */   
   fclose(pFile);

   //create sce.in file
   int iniflg = 0;
   if(m_bUseInitPt) iniflg = 1;
   FILE * pOut = fopen("sce.in", "w");
   fprintf(pOut, "%d  %d  %lf  %d  %d  1\n", 
           m_Budget, m_Kstop, m_Pcento, m_NumComplexes, m_Seed);
   fprintf(pOut, "%d  %d  %d  %d  %d  2\n", 
           m_PtsPerComplex, m_PtsPerSubComplex, m_NumEvoSteps, m_MinComplexes, iniflg);
   for(i = 0; i < m_np; i++)
   {
      fprintf(pOut, "%E %E %E\n", m_pParams[i], m_pLower[i], m_pUpper[i]);
   }
   fclose(pOut);
} /* end InitFromFile() */

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void SCEUA::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Budget                   : %d\n", m_Budget);
    fprintf(pFile, "Loop Stagnation Criteria : %d\n", m_Kstop);
    fprintf(pFile, "Pct Change Criteria      : %lf\n", m_Pcento);
    fprintf(pFile, "Number of Complexes      : %d\n", m_NumComplexes);
    fprintf(pFile, "Points Per Complex       : %d\n", m_PtsPerComplex);
    fprintf(pFile, "Points Per Sub-Complex   : %d\n", m_PtsPerSubComplex);
    fprintf(pFile, "Num. of Evolution Steps  : %d\n", m_NumEvoSteps);
    fprintf(pFile, "Min. Num. of Complexes   : %d\n", m_MinComplexes);

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Pct. Complete\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void SCEUA::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm                : Shuffled Complex Evolution (SCE)\n");
    fprintf(pFile, "Budget                   : %d\n", m_Budget);
    fprintf(pFile, "Loop Stagnation Criteria : %d\n", m_Kstop);
    fprintf(pFile, "Pct Change Criteria      : %lf\n", m_Pcento);
    fprintf(pFile, "Number of Complexes      : %d\n", m_NumComplexes);
    fprintf(pFile, "Points Per Complex       : %d\n", m_PtsPerComplex);
    fprintf(pFile, "Points Per Sub-Complex   : %d\n", m_PtsPerSubComplex);
    fprintf(pFile, "Num. of Evolution Steps  : %d\n", m_NumEvoSteps);
    fprintf(pFile, "Min. Num. of Complexes   : %d\n", m_MinComplexes);
    fprintf(pFile, "Total Evals              : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Loop the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start               : Resumed from loop {} ({})\n", m_ResumedLoop, CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish an interrupted loop. The other points were restored from its checkpoint, or found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves  : {} of {} points solved to complete loop {}\n", m_ResumedSolves, m_ResumedPoints, m_ResumedLoop);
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
SCEUA_Program()

Optimize the model using SCE.
**************************************************************************************************************************************************************/
void SCEUA_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the SCEUA algorithm
       SCEUA *SCE = new SCEUA();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       SCE->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
} /* end SCEUA_Program() */
