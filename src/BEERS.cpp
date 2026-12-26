/**************************************************************************************************************************************************************

Balanced Exploration-Exploitation Random Search (BEERS) applies a balanced approach to randomly search a parameter space. The search initially favors
exploration of the search space and will try to maximize the distance between points that are evaluated. As the search progresses the algorithm favors
exploitation and will favor points that are close to the current optimal. To facilitate exploration vs. exploitation the algorithm maintains an archive of
every point that is ever evaluated during the search.

Each candidate depends on the objective of every previously evaluated candidate, so the samples are evaluated one at a time using the shared MPI
work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "BEERS.h"
#include "WriteUtility2.h"

// Include C++ classes
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for the checkpoint file
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants


/**************************************************************************************************************************************************************
Checkpoint constants

The search is a single step, so there is one checkpoint file, OstBeersSearch_0.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that a restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr int kSearch = 0;                                              // Number of the only step
constexpr std::string_view kCheckpointStem = "OstBeersSearch_";         // Stem of the checkpoint file name
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file name
constexpr std::string_view kCheckpointHeader = "OstrichBeersCheckpoint"; // First keyword of the checkpoint file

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
std::string_view CheckpointStatusName(BeersCheckpointStatus status) {
    switch (status) {
        case BeersCheckpointStatus::Pending: return "pending";
        case BeersCheckpointStatus::Evaluated: return "evaluated";
        case BeersCheckpointStatus::Complete: return "complete";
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
        LogError(ERR_FILE_IO, std::format("Unable to update the BEERS checkpoint {}", CheckpointPath(kSearch).string()).c_str());
        return false;
    }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Reads the BEERS configuration from the input file. If the block is not present, the default number of samples is used.
**************************************************************************************************************************************************************/
BEERS::BEERS() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    // Read the BEERS information from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile == NULL) {
        LogError(ERR_FILE_IO, "Couldn't open BEERS config. file. Using Defaults");
    }
    else {
        // Identify the BEERS block within the file
        if (CheckToken(pFile, "BeginBEERS", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndBEERS", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginBEERS", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndBEERS") == NULL) {
                if (strstr(line, "NumSamples") != NULL) {
                    sscanf(line, "%s %d", tmp, &m_NumSamples);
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
            // The algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default algorithm setup.");
        }

        fclose(pFile);
    }

    // Validate the number of samples
    if (m_NumSamples < 1) {
        LogError(ERR_FILE_IO, "Invalid number of BEERS samples, defaulting to 1");
        m_NumSamples = 1;
    }

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by BEERS and it's member variables
**************************************************************************************************************************************************************/
void BEERS::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if a checkpoint file of a BEERS analysis is in the working directory.
**************************************************************************************************************************************************************/
bool BEERS::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the name of the checkpoint file, for messages to the user.
**************************************************************************************************************************************************************/
std::string BEERS::CheckpointFilePattern(void) {
    return CheckpointPath(kSearch).filename().string();
}

/**************************************************************************************************************************************************************
DescribeSetup()

Collects the settings of the analysis and the parameters with their bounds, so that they can be written to the checkpoint or compared with it.
**************************************************************************************************************************************************************/
BeersSetup BEERS::DescribeSetup(void) {

    BeersSetup setup;
    setup.numSamples = m_NumSamples;

    // Parameters and their bounds, in the order used by the samples
    setup.parameterNames = ParameterNames();
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        setup.lowerBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetLowerBoundTransformed());
        setup.upperBounds.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetUpperBoundTransformed());
    }
    return setup;
}

/**************************************************************************************************************************************************************
WriteCheckpointPending()

Appends the setup of the analysis. This is written once when the search starts, which creates the file, and once each time the search is resumed. When
reading, the last pending section gives the setup. The samples before it are kept.
**************************************************************************************************************************************************************/
void BEERS::WriteCheckpointPending(void) {

    // A new file starts by identifying the file format and the step
    std::string text;
    if (!CheckpointsExist()) {
        text += std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
        text += std::format("Search {}\n", kSearch);
    }
    text += "BeginPending\n";

    // Settings of the analysis, using the same keywords as the input file
    const BeersSetup setup = DescribeSetup();
    text += std::format("NumSamples {}\n", setup.numSamples);

    // Parameter names, each preceded by a space
    text += "Parameters";
    for (const std::string& name : setup.parameterNames) {
        text += " " + name;
    }

    // Parameter bounds
    text += "\nLowerBounds " + FormatRoundTrip(setup.lowerBounds) + "\n";
    text += "UpperBounds " + FormatRoundTrip(setup.upperBounds) + "\n";
    text += "EndPending\n";
    AppendToCheckpoint(text);

    // The search is under way, so it is no longer marked as finished
    m_bCheckpointEvaluated = false;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointSample()

Appends the sample that is about to be solved, and the number of random numbers used so far. The section is numbered with the sample.
**************************************************************************************************************************************************************/
void BEERS::WriteCheckpointSample(void) {

    std::string text = std::format("BeginSample {}\n", m_CurSample + 1);
    text += std::format("RandomNumbers {}\n", m_NumRandoms);
    text += "Values " + FormatRoundTrip(m_Sample) + "\n";

    // Close the section, which marks the sample as usable
    text += "EndSample\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the objective of the sample, once it has been solved and recorded. The section is numbered with the sample, which has already been counted. The ranks
and probabilities of the archive are not written, since they follow from the objectives.
**************************************************************************************************************************************************************/
void BEERS::WriteCheckpointResults(double objective) {
    AppendToCheckpoint(std::format("BeginResults {}\nObjective {}\nEndResults\n", m_CurSample, objective));
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the final result of the search. It is written for the reader's benefit; when resuming, the result is rebuilt from the samples.
**************************************************************************************************************************************************************/
void BEERS::WriteCheckpointEvaluated(void) {

    // Progress of the search and the best solution
    std::string text = "BeginEvaluated\n";
    text += std::format("NumEvaluated {}\n", m_CurSample);
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative " + FormatRoundTrip(m_BestAlternative) + "\n";
    text += "EndEvaluated\n";

    // Remember that the result is in the file
    m_bCheckpointEvaluated = AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker, once the analysis has ended.
**************************************************************************************************************************************************************/
void BEERS::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint("Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helper
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the setup, given its keyword and the values that follow it. Returns false if the keyword is unknown or the value is
malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, BeersSetup& setup) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        setup.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Everything else is one or more numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers || numbers->empty()) { return false; }

    // The number of samples, then the bounds, which hold one number per parameter
    if (key == "NumSamples") { setup.numSamples = static_cast<int>(numbers->front()); }
    else if (key == "LowerBounds") { setup.lowerBounds = std::move(*numbers); }
    else if (key == "UpperBounds") { setup.upperBounds = std::move(*numbers); }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads the checkpoint file and collects every sample. Returns nothing if the file is not a checkpoint of this version, has no complete pending section, or is
inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored.
**************************************************************************************************************************************************************/
std::optional<BeersCheckpoint> BEERS::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Contents of the file, and the values of the section being read. The latter are discarded if the section is never closed.
    BeersCheckpoint checkpoint;                                         // Contents up to the last complete section
    BeersSetup setup;                                                   // Pending section being read
    std::vector<double> sample;                                         // Sample being read
    std::optional<double> randomNumbers;                                // Random numbers used up to the sample being read
    std::optional<double> objective;                                    // Objective being read

    // State of the reader
    std::string section;                                                // Name of the section the current line belongs to, empty between sections
    std::optional<int> sampleNumber;                                    // Number of the current sample or results section
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed

    // Read the file one line at a time
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // The sample that a new sample or results section must belong to
        const int nextSample = static_cast<int>(checkpoint.samples.size()) + 1;

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == kCheckpointHeader) {
            checkpoint.version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending" || key == "BeginSample" || key == "BeginResults" || key == "BeginEvaluated") {
            section = key.substr(std::string_view("Begin").size());
            sampleNumber = values.empty() ? std::nullopt : ParseInt(values[0]);
            setup = BeersSetup{};
            sample.clear();
            randomNumbers.reset();
            objective.reset();
            valid = true;

        // End of the pending section, which replaces the setup. The search continues, so it is no longer finished.
        } else if (key == "EndPending" && section == "Pending") {
            if (!valid) { return std::nullopt; }
            checkpoint.setup = std::move(setup);
            checkpoint.status = BeersCheckpointStatus::Pending;
            started = true;
            section.clear();

        // End of the sample, which is now waiting for its result. It replaces a sample that was given up when the search was resumed.
        } else if (key == "EndSample" && section == "Sample") {
            if (!started || !valid || !randomNumbers || sampleNumber != nextSample || sample.size() != checkpoint.setup.parameterNames.size()) {
                return std::nullopt;
            }
            checkpoint.randomNumbers = static_cast<long long>(*randomNumbers);
            checkpoint.waiting = std::move(sample);
            section.clear();

        // End of the results, which finish the waiting sample
        } else if (key == "EndResults" && section == "Results") {
            if (!valid || !objective || sampleNumber != nextSample || checkpoint.waiting.empty()) { return std::nullopt; }
            checkpoint.samples.push_back(std::move(checkpoint.waiting));
            checkpoint.objectives.push_back(*objective);
            checkpoint.waiting.clear();
            section.clear();

        // End of the search, followed by the completion marker
        } else if (key == "EndEvaluated" && section == "Evaluated") {
            checkpoint.status = BeersCheckpointStatus::Evaluated;
            section.clear();
        } else if (key == "Complete" && section.empty()) {
            // The marker only counts after the final result
            if (checkpoint.status == BeersCheckpointStatus::Evaluated) { checkpoint.status = BeersCheckpointStatus::Complete; }

        // Values of the pending section
        } else if (section == "Pending") {
            valid = valid && ReadPendingValue(key, values, setup);

        // Values of the sample and results sections. An unreadable value is left empty, and rejected at the end of the section.
        } else if (section == "Sample" && key == "Values") {
            sample = ParseDoubles(values).value_or(std::vector<double>{});
        } else if (section == "Sample" && key == "RandomNumbers") {
            randomNumbers = values.empty() ? std::nullopt : ParseDouble(values[0]);
        } else if (section == "Results" && key == "Objective") {
            objective = values.empty() ? std::nullopt : ParseDouble(values[0]);
        } else if (section == "Sample" || section == "Results") {
            valid = false;
        }

        // Any other line is part of the final result, or was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || !started) { return std::nullopt; }

    // The bounds must hold one value per parameter
    const std::size_t numberOfParameters = checkpoint.setup.parameterNames.size();
    if (numberOfParameters == 0 || checkpoint.setup.lowerBounds.size() != numberOfParameters ||
        checkpoint.setup.upperBounds.size() != numberOfParameters) {
        return std::nullopt;
    }

    // Return the checkpoint to the calling function
    checkpoint.file = path;
    return checkpoint;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output file is started and the setup is checkpointed. The samples are generated and solved by Optimize().
**************************************************************************************************************************************************************/
void BEERS::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("BEERS", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Checkpoint the start of the search
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- The number of samples takes its value from the current input file, so raising it extends the search.
- Solved samples outside the current parameter bounds are left out of the archive, but still count towards the number of samples.
- An interrupted sample is solved first. If it is outside the current bounds, a new sample is generated instead.
Nothing is written to the checkpoint if there is nothing left to solve.
**************************************************************************************************************************************************************/
void BEERS::RestoreCheckpoint(BeersCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} after sample {} ({})", checkpoint.file.filename().string(), checkpoint.samples.size(),
                             CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Setup
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const BeersSetup& previous = checkpoint.setup;                      // Setup of the previous run
    const BeersSetup current = DescribeSetup();                         // Setup in the input file

    // The parameters must be the same, in the same order, for the samples to have the same meaning
    if (previous.parameterNames != current.parameterNames) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    // The current number of samples is used
    if (previous.numSamples != current.numSamples) {
        note(std::format("NumSamples changed from {} to {}", previous.numSamples, current.numSamples));
    }

    // Report each parameter whose bounds changed
    bool boundsChanged = false;
    for (std::size_t entryParameter = 0; entryParameter < current.parameterNames.size(); entryParameter++) {
        if (previous.lowerBounds[entryParameter] != current.lowerBounds[entryParameter] ||
            previous.upperBounds[entryParameter] != current.upperBounds[entryParameter]) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", current.parameterNames[entryParameter],
                             previous.lowerBounds[entryParameter], previous.upperBounds[entryParameter],
                             current.lowerBounds[entryParameter], current.upperBounds[entryParameter]));
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Build the archive from the solved samples inside the current bounds. The bounds may also have changed in an earlier run, so this is always checked.
    m_CurSample = static_cast<int>(checkpoint.samples.size());
    for (std::size_t entrySample = 0; entrySample < checkpoint.samples.size(); entrySample++) {
        if (IsInsideBounds(checkpoint.samples[entrySample])) {
            AddToArchive(checkpoint.samples[entrySample], checkpoint.objectives[entrySample]);
        }
    }

    // Report the effect of new bounds
    if (boundsChanged) {
        note(std::format("{} of {} solved samples are inside the new bounds", m_Archive.size(), m_CurSample));
    }

    // Solve the interrupted sample first, unless new bounds exclude it
    if (!checkpoint.waiting.empty() && !IsInsideBounds(checkpoint.waiting)) {
        note("The interrupted sample is outside the new bounds, so a new sample will be generated");
    } else {
        m_Sample = std::move(checkpoint.waiting);
    }

    // The random sequence starts again from the seed when OSTRICH is started. Skip the numbers that were already used, so that the search continues with new
    // candidates.
    while (m_NumRandoms < checkpoint.randomNumbers) {
        NextRandom();
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the search resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedSample = m_CurSample;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointEvaluated = (checkpoint.status != BeersCheckpointStatus::Pending);
    m_bCheckpointComplete = (checkpoint.status == BeersCheckpointStatus::Complete);

    // Checkpoint the current setup, if the search continues
    if (!IsSearchFinished()) {
        WriteCheckpointPending();
    }
}

/**************************************************************************************************************************************************************
Calibrate()

Solve the Least-Squares minimization problem using BEERS.
**************************************************************************************************************************************************************/
void BEERS::Calibrate(void) {
    Optimize();
}

/**************************************************************************************************************************************************************
IsSearchFinished()

Returns true if the requested number of samples has been evaluated. If a warm start with new bounds left no sample in the archive, at least one more is needed
to have a solution.
**************************************************************************************************************************************************************/
bool BEERS::IsSearchFinished(void) {
    return m_CurSample >= m_NumSamples && !m_Archive.empty();
}

/**************************************************************************************************************************************************************
EvaluateSample()

Evaluates a sample, adds it to the archive, and records and checkpoints the result. A new sample is generated unless the sample of an interrupted run is
waiting. The first sample is always recorded, as run 0. Other samples are only recorded if they improve the best solution.
**************************************************************************************************************************************************************/
void BEERS::EvaluateSample(void) {

    // A sample is only waiting if it was restored from a checkpoint
    const bool restored = !m_Sample.empty();

    if (!restored) {
        if (m_CurSample == 0) {
            // The first sample has nothing to be compared with
            m_Sample = GenerateSample();
        } else {
            // Assign model probabilities, then select a candidate using the archive
            AssignModelProbs(m_BestObjective);
            WriteArchive();
            m_Sample = SelectCandidate();
        }

        // Apply integer rounding, and checkpoint the sample before it is solved
        m_Sample = ApplyParameterGroup(m_Sample);
        WriteCheckpointSample();
    }

    // Evaluate the sample
    const int solvesBefore = m_NumSolves;
    const double objective = Evaluate(m_Sample);
    if (restored) { m_ResumedSolves = m_NumSolves - solvesBefore; }

    // Add the sample to the archive and update the best solution
    const bool improved = AddToArchive(m_Sample, objective);
    m_CurSample++;

    // Record an improvement, unless this was done before the search was interrupted
    if (improved) {
        const int run = (m_CurSample == 1) ? 0 : m_CurSample;
        const int samplesRemaining = (m_CurSample < m_NumSamples) ? m_NumSamples - m_CurSample : 0;
        SetParameterGroup(m_BestAlternative);
        if (!restored || !IsIterationRecorded(run)) {
            WriteRecord2(run, m_BestObjective, (double)samplesRemaining, m_pObsGroup, m_pObjFunc, m_pParamGroup);
        }
    }

    // Checkpoint the result. The next pass needs a new sample.
    WriteCheckpointResults(objective);
    m_Sample.clear();
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using BEERS. A random first sample is evaluated, then each subsequent candidate is generated randomly and accepted with a
probability that blends exploration (distance to the nearest archived point) and exploitation (quality of the nearest archived point). The weight given
to exploitation increases linearly with the number of samples.

The search is checkpointed before and after each sample is solved. When warm starting, the previous model solves are loaded into the cache, the archive is
rebuilt from the checkpoint, and a sample that was interrupted is solved before the search continues. The cache is only checked if caching is enabled in the
input file; otherwise the interrupted sample is solved again.

The checkpoint file is never deleted. A new analysis (without warm start) stops with an error if a checkpoint file from a previous analysis is present, so that
it is neither overwritten nor mistaken for the checkpoint of the new analysis.
**************************************************************************************************************************************************************/
void BEERS::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<BeersCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadCheckpointFile(CheckpointPath(kSearch));
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable BEERS checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

        // The archive sets the best solution, using only the samples inside the current bounds
        m_BestObjective = INFINITY;
        m_BestAlternative.clear();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("A checkpoint file from a previous BEERS analysis ({}) was found in {}. To resume that analysis, set OstrichWarmStart to "
                                  "yes. To start a new analysis, move or delete this file first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Extracting the starting values from the model output is not available for BEERS
    if (m_pParamGroup->CheckExtraction()) {
        const char* msg = "Parameter extraction is not available for the BEERS algorithm. A random first sample will be used.";
        LogError(ERR_FILE_IO, msg);
        std::cout << msg << std::endl;
    }

    // Store the search space information
    const BeersSetup setup = DescribeSetup();
    m_Min = setup.lowerBounds;
    for (std::size_t entryParameter = 0; entryParameter < setup.lowerBounds.size(); entryParameter++) {
        m_Range.push_back(setup.upperBounds[entryParameter] - setup.lowerBounds[entryParameter]);
    }
    m_MaxDist = sqrt((double)m_Range.size());

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Restore the previous search, or start a new one
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }

    // Main optimization loop. A finished search that was resumed goes straight past it.
    while (!IsSearchFinished()) {
        EvaluateSample();
    }

    // Write the final archive, including the last evaluated sample
    AssignModelProbs(m_BestObjective);
    WriteArchive();

    // Mark the end of the analysis, unless a resumed analysis was already finished
    if (!m_bCheckpointEvaluated) { WriteCheckpointEvaluated(); }
    if (!m_bCheckpointComplete) { WriteCheckpointComplete(); }

    // Terminate the secondary workers and let them clean up.
    TerminateWorkers();

    // Set the best solution into the parameter group and write the algorithm metrics
    SetParameterGroup(m_BestAlternative);
    WriteEndingMetrics();

} /* end Optimize() */

/**************************************************************************************************************************************************************
NextRandom()

Returns a uniform random number from 0 to 1. The numbers are counted, so that a warm start can continue the sequence.
**************************************************************************************************************************************************************/
double BEERS::NextRandom(void) {
    m_NumRandoms++;
    return (double)MyRand() / (double)MY_RAND_MAX;
}

/**************************************************************************************************************************************************************
GenerateSample()

Generates a sample by drawing each parameter uniformly from its (transformed) bounds.
**************************************************************************************************************************************************************/
std::vector<double> BEERS::GenerateSample(void) {

    std::vector<double> sample;
    for (std::size_t entryParameter = 0; entryParameter < m_Range.size(); entryParameter++) {
        sample.push_back((NextRandom() * m_Range[entryParameter]) + m_Min[entryParameter]);
    }
    return sample;
}

/**************************************************************************************************************************************************************
SelectCandidate()

Generates random samples until one is accepted. The acceptance probability blends exploration and exploitation, with weights that depend on the fraction of the
samples that has been evaluated.
**************************************************************************************************************************************************************/
std::vector<double> BEERS::SelectCandidate(void) {

    // Compute exploration and exploitation weights. The limit only matters if a warm start needs more samples than requested.
    double Wexploit = ((double)(m_CurSample + 1) / (double)m_NumSamples);
    if (Wexploit > 1.00) { Wexploit = 1.00; }
    const double Wexplore = 1.00 - Wexploit;

    // The minimum acceptance probability increases with each attempt, which ensures that a candidate is eventually selected
    for (m_MinProbAccept = 0.00; ; m_MinProbAccept += 1E-6) {
        const std::vector<double> candidate = GenerateSample();

        // Compute exploitation and exploration probabilities
        double Pexploit, Pexplore;
        CalcProbabilities(candidate, Pexploit, Pexplore);

        double Paccept = (Wexploit * Pexploit) + (Wexplore * Pexplore);
        if (Paccept < m_MinProbAccept) {
            Paccept = m_MinProbAccept;
        }

        // Accept the candidate with this probability
        if (NextRandom() < Paccept) { return candidate; }
    }
}

/**************************************************************************************************************************************************************
AddToArchive()

Adds an evaluated sample to the archive, and updates the ranks and the best solution. Returns true if the sample is the best so far. The first sample of the
archive is always the best, even if its evaluation failed.
**************************************************************************************************************************************************************/
bool BEERS::AddToArchive(const std::vector<double>& sample, double objective) {

    const bool improved = m_Archive.empty() || objective < m_BestObjective;

    // Add the sample, then adjust the ranks of the archive
    ArchiveMember member;
    member.X = sample;
    member.F = objective;
    m_Archive.push_back(member);
    AdjustRanks((int)m_Archive.size() - 1);

    // Update the best solution
    if (improved) {
        m_BestObjective = objective;
        m_BestAlternative = sample;
    }
    return improved;
}

/**************************************************************************************************************************************************************
IsInsideBounds()

Returns true if every value of a sample is inside the current bounds of its parameter.
**************************************************************************************************************************************************************/
bool BEERS::IsInsideBounds(const std::vector<double>& sample) {

    for (std::size_t entryParameter = 0; entryParameter < sample.size(); entryParameter++) {
        // Rounding can place a sample just past a bound, so allow for a tiny difference
        const double tolerance = 1e-9 * m_Range[entryParameter];
        const double distance = sample[entryParameter] - m_Min[entryParameter];
        if (distance < -tolerance || distance > m_Range[entryParameter] + tolerance) {
            return false;
        }
    }
    return true;
}

/**************************************************************************************************************************************************************
Evaluate()

Evaluates a single sample using the shared MPI work-farming functionality.
**************************************************************************************************************************************************************/
double BEERS::Evaluate(std::vector<double> parameters) {

    std::vector<std::vector<double>> samples = { parameters };
    std::vector<double> objectives(1, INFINITY);
    ManageSingleObjectiveIterations(samples, 0, (int)parameters.size(), objectives);

    return objectives[0];
}

/**************************************************************************************************************************************************************
ApplyParameterGroup()

Set a parameter set (transformed values) into the parameter group and read back the values. Integer parameters are rounded, so that the archived values
are the values that will be evaluated.
**************************************************************************************************************************************************************/
std::vector<double> BEERS::ApplyParameterGroup(std::vector<double> parameters) {

    SetParameterGroup(parameters);
    for (size_t entryParameter = 0; entryParameter < parameters.size(); entryParameter++) {
        parameters[entryParameter] = m_pParamGroup->GetParamPtr((int)entryParameter)->GetEstimatedValueTransformed();
    }
    return parameters;
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Set a parameter set (transformed values) into the parameter group
**************************************************************************************************************************************************************/
void BEERS::SetParameterGroup(std::vector<double> parameters) {

    for (size_t entryParameter = 0; entryParameter < parameters.size(); entryParameter++) {
        m_pParamGroup->GetParamPtr((int)entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
AdjustRanks()

Iterate through the archive and adjust ranks based on newest insertion.
**************************************************************************************************************************************************************/
void BEERS::AdjustRanks(int currentIndex) {

    ArchiveMember& current = m_Archive[currentIndex];
    for (int entryMember = 0; entryMember < (int)m_Archive.size(); entryMember++) {
        if (entryMember == currentIndex) continue;

        if (m_Archive[entryMember].F <= current.F) {
            current.Z++;
        }
        else {
            m_Archive[entryMember].Z++;
        }
    }
}

/**************************************************************************************************************************************************************
AssignModelProbs()

Compute the likelihood of each model in the current archive. If the best objective is not positive (or not finite, which happens when every evaluation
has failed), the probability is based on the rank instead of the objective ratio.
**************************************************************************************************************************************************************/
void BEERS::AssignModelProbs(double Fbest) {

    for (ArchiveMember& member : m_Archive) {
        if ((Fbest <= 0.00) || !std::isfinite(Fbest)) {
            member.P = 1.00 / (member.Z + 1);
        }
        else {
            member.P = Fbest / member.F;
        }
    }
}

/**************************************************************************************************************************************************************
CalcProbabilities()

Calculate the probability of accepting a candidate solution based on explorative and exploitative behavior.
**************************************************************************************************************************************************************/
void BEERS::CalcProbabilities(const std::vector<double>& candidate, double& Pexploit, double& Pexplore) {

    Pexplore = 1.00;
    Pexploit = 1.00;
    if (m_CurSample < 2 || m_Archive.empty()) return;

    // Compute distance to nearest point in archive
    double dmin = NEARLY_HUGE;
    int numberOfParameters = (int)candidate.size();

    for (const ArchiveMember& member : m_Archive) {
        // Compute normalized distance between points
        double dtst = 0.00;
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            double x1i = (member.X[entryParameter] - m_Min[entryParameter]) / m_Range[entryParameter];
            double x2i = (candidate[entryParameter] - m_Min[entryParameter]) / m_Range[entryParameter];

            dtst += ((x2i - x1i) * (x2i - x1i));
        }
        dtst = sqrt(dtst);

        // Re-assign min distance, if needed
        if (dtst < dmin) {
            dmin = dtst;
            Pexploit = member.P;
        }
    }

    // Exploration acceptance probability is ratio of min and max distance
    Pexplore = (dmin / m_MaxDist);
}

/**************************************************************************************************************************************************************
WriteArchive()

Write out archive.
**************************************************************************************************************************************************************/
void BEERS::WriteArchive(void) {

    FILE* pOut = fopen("OstArchive.txt", "w");
    if (pOut == NULL) return;

    for (const ArchiveMember& member : m_Archive) {
        fprintf(pOut, "%E  ", member.F);
        fprintf(pOut, "%04d  ", (int)(member.Z));
        fprintf(pOut, "%E  ", member.P);
        for (size_t entryParameter = 0; entryParameter < member.X.size(); entryParameter++) {
            fprintf(pOut, "%E  ", member.X[entryParameter]);
        }
        fprintf(pOut, "\n");
    }
    fclose(pOut);
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for BEERS.
**************************************************************************************************************************************************************/
void BEERS::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Desired Samples         : %d\n", m_NumSamples);

    // Write the parameter header to the file
    fprintf(pFile, "Run   ");
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Samples_Remaining\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void BEERS::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Balanced Exploration-Exploitation Random Search\n");
    fprintf(pFile, "Desired Samples         : %d\n", m_NumSamples);
    fprintf(pFile, "Actual Samples          : %d\n", m_CurSample);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Progress of the search when it stopped, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed after sample {} ({})\n", m_ResumedSample, CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish the interrupted sample. Zero means that it was found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of 1 samples solved to complete sample {}\n", m_ResumedSolves, m_ResumedSample + 1);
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
BEERS_Program()

Calibrate or optimize the model using BEERS.
**************************************************************************************************************************************************************/
void BEERS_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        BEERS* TheAlg = new BEERS();

        if (TheAlg->GetObjectiveFunctionType() == OBJ_FUNC_WSSE) { TheAlg->Calibrate(); }
        else { TheAlg->Optimize(); }

    } else {
        // This is a secondary worker. Create the secondary worker and call the work routine
        ModelWorker worker = ModelWorker(true);

        // Start the work in the processor
        worker.WorkMPI();
    }
} /* end BEERS_Program() */
