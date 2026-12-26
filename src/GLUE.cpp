/**************************************************************************************************************************************************************

Generalized Likelihood Uncertainty Estimation (GLUE), as described in Beven and Binley (1992). GLUE repeatedly draws batches of uniformly random parameter
sets and retains the best NumBehavioral samples. Samples with an objective below the behavioral threshold are considered behavioral. The search ends when
the desired number of behavioral samples has been found, or when the sample budget (MaxSamples) has been consumed. Each batch of samples is solved using
the MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

// Include the class header
#include "GLUE.h"
#include "WriteUtility2.h"

// Include C++ classes
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for the checkpoint file
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants


/**************************************************************************************************************************************************************
Checkpoint constants

The search is a single step, so there is one checkpoint file, OstGlueSearch_0.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that a restored search is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr int kSearch = 0;                                              // Number of the only step
constexpr std::string_view kCheckpointStem = "OstGlueSearch_";          // Stem of the checkpoint file name
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file name
constexpr std::string_view kCheckpointHeader = "OstrichGlueCheckpoint"; // First keyword of the checkpoint file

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
std::string_view CheckpointStatusName(GlueCheckpointStatus status) {
    switch (status) {
        case GlueCheckpointStatus::Pending: return "pending";
        case GlueCheckpointStatus::Evaluated: return "evaluated";
        case GlueCheckpointStatus::Complete: return "complete";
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
        LogError(ERR_FILE_IO, std::format("Unable to update the GLUE checkpoint {}", CheckpointPath(kSearch).string()).c_str());
        return false;
    }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Reads the GLUE configuration from the BeginGLUE block of the OSTRICH input file. Default values are used for any settings that are not specified.
**************************************************************************************************************************************************************/
GLUE::GLUE() {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();

    // Read the GLUE configuration from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile == NULL) {
        // Couldn't open the file. Use the defaults and log the error.
        LogError(ERR_FILE_IO, "Couldn't open GLUE config. file. Using Defaults");
    }
    else {
        // Identify the GLUE block within the file
        if (CheckToken(pFile, "BeginGLUE", inputFilename) == true) {
            // Identify the end of the algorithm parameter block
            FindToken(pFile, "EndGLUE", inputFilename);
            rewind(pFile);

            // Import data starting from the beginning of the block
            FindToken(pFile, "BeginGLUE", inputFilename);
            line = GetNxtDataLine(pFile, inputFilename);

            while (strstr(line, "EndGLUE") == NULL) {
                if (strstr(line, "SamplesPerIter") != NULL) {
                    sscanf(line, "%s %d", tmp, &m_SamplesPerIter);
                    if (m_SamplesPerIter < 1) {
                        LogError(ERR_FILE_IO, "Invalid GLUE setting. Defaulting to 10.");
                        m_SamplesPerIter = 10;
                    }
                }
                else if (strstr(line, "NumBehavioral") != NULL) {
                    sscanf(line, "%s %d", tmp, &m_NumDesired);
                    if (m_NumDesired < 1) {
                        LogError(ERR_FILE_IO, "Invalid GLUE setting. Defaulting to 10.");
                        m_NumDesired = 10;
                    }
                }
                else if (strstr(line, "MaxSamples") != NULL) {
                    sscanf(line, "%s %lld", tmp, &m_MaxSamples);
                    if (m_MaxSamples < 1) {
                        LogError(ERR_FILE_IO, "Invalid GLUE setting. Defaulting to 100.");
                        m_MaxSamples = 100;
                    }
                }
                else if (strstr(line, "Threshold") != NULL) {
                    sscanf(line, "%s %lf", tmp, &m_Threshold);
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
            // The GLUE algorithm has been specified but there is no input block. Log an error.
            LogError(ERR_FILE_IO, "Using default GLUE setup.");
        }

        fclose(pFile);
    }

    // Initialize the list of retained samples
    m_Behavioral = std::vector<Sample>(m_NumDesired);

    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the GLUE algorithm and it's member variables
**************************************************************************************************************************************************************/
void GLUE::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if a checkpoint file of a GLUE analysis is in the working directory.
**************************************************************************************************************************************************************/
bool GLUE::CheckpointsExist(void) {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the name of the checkpoint file, for messages to the user.
**************************************************************************************************************************************************************/
std::string GLUE::CheckpointFilePattern(void) {
    return CheckpointPath(kSearch).filename().string();
}

/**************************************************************************************************************************************************************
DescribeSetup()

Collects the settings of the analysis and the parameters with their bounds, so that they can be written to the checkpoint or compared with it.
**************************************************************************************************************************************************************/
GlueSetup GLUE::DescribeSetup(void) {

    // Settings from the input file
    GlueSetup setup;
    setup.samplesPerIteration = m_SamplesPerIter;
    setup.numDesired = m_NumDesired;
    setup.maxSamples = m_MaxSamples;
    setup.threshold = m_Threshold;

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
void GLUE::WriteCheckpointPending(void) {

    // A new file starts by identifying the file format and the step
    std::string text;
    if (!CheckpointsExist()) {
        text += std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
        text += std::format("Search {}\n", kSearch);
    }
    text += "BeginPending\n";

    // Settings of the analysis, using the same keywords as the input file
    const GlueSetup setup = DescribeSetup();
    text += std::format("SamplesPerIter {}\n", setup.samplesPerIteration);
    text += std::format("NumBehavioral {}\n", setup.numDesired);
    text += std::format("MaxSamples {}\n", setup.maxSamples);
    text += std::format("Threshold {}\n", setup.threshold);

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
WriteCheckpointSamples()

Appends the samples that are about to be solved. The section is numbered with their iteration.
**************************************************************************************************************************************************************/
void GLUE::WriteCheckpointSamples(void) {

    std::string text = std::format("BeginSamples {}\n", m_CurIter + 1);

    // Write each sample on its own line, identified by its index in the iteration
    for (std::size_t entrySample = 0; entrySample < m_Samples.size(); entrySample++) {
        text += std::format("Sample {} {}\n", entrySample, FormatRoundTrip(m_Samples[entrySample]));
    }

    // Close the section, which marks the samples as usable
    text += "EndSamples\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the objectives of the samples, once they have been solved and recorded. The section is numbered with the iteration, which has already been counted.
The retained samples are not written, since they follow from the objectives.
**************************************************************************************************************************************************************/
void GLUE::WriteCheckpointResults(const std::vector<double>& objectives) {

    std::string text = std::format("BeginResults {}\n", m_CurIter);

    // Write each objective on its own line, identified by the index of its sample
    for (std::size_t entrySample = 0; entrySample < objectives.size(); entrySample++) {
        text += std::format("Objective {} {}\n", entrySample, objectives[entrySample]);
    }

    // Close the section, which marks the iteration as finished
    text += "EndResults\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the final result of the search. It is written for the reader's benefit; when resuming, the result is rebuilt from the samples.
**************************************************************************************************************************************************************/
void GLUE::WriteCheckpointEvaluated(void) {

    // Progress of the search
    std::string text = "BeginEvaluated\n";
    text += std::format("Iterations {}\n", m_CurIter);
    text += std::format("NumSamples {}\n", m_NumSamples);
    text += std::format("NumFound {}\n", m_NumFound);

    // Best solution, which is empty if no sample could be solved (no space is written after the keyword then)
    text += std::format("BestObjective {}\n", m_BestObjective);
    text += "BestAlternative" + std::string(m_BestAlternative.empty() ? "" : " ") + FormatRoundTrip(m_BestAlternative) + "\n";
    text += "EndEvaluated\n";

    // Remember that the result is in the file
    m_bCheckpointEvaluated = AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker, once the analysis has ended.
**************************************************************************************************************************************************************/
void GLUE::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint("Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of the checkpoint file, given the values that follow its keyword.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the setup. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, GlueSetup& setup) {

    // Parameter names are kept as text
    if (key == "Parameters") {
        setup.parameterNames.assign(values.begin(), values.end());
        return true;
    }

    // Everything else is one or more numbers
    std::optional<std::vector<double>> numbers = ParseDoubles(values);
    if (!numbers || numbers->empty()) { return false; }

    // Settings, which hold a single number
    if (key == "SamplesPerIter") { setup.samplesPerIteration = static_cast<int>(numbers->front()); }
    else if (key == "NumBehavioral") { setup.numDesired = static_cast<int>(numbers->front()); }
    else if (key == "MaxSamples") { setup.maxSamples = static_cast<long long>(numbers->front()); }
    else if (key == "Threshold") { setup.threshold = numbers->front(); }

    // Bounds, which hold one number per parameter
    else if (key == "LowerBounds") { setup.lowerBounds = std::move(*numbers); }
    else if (key == "UpperBounds") { setup.upperBounds = std::move(*numbers); }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

/**************************************************************************************************************************************************************
IsNextIndex()

Returns true if the first value is the expected index. Samples and objectives are written in order, so each index must follow the one before it.
**************************************************************************************************************************************************************/
bool IsNextIndex(std::span<const std::string> values, std::size_t expected) {
    return !values.empty() && ParseInt(values[0]) == static_cast<int>(expected);
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads the checkpoint file and collects the samples of every iteration. Returns nothing if the file is not a checkpoint of this version, has no complete
pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored.
**************************************************************************************************************************************************************/
std::optional<GlueCheckpoint> GLUE::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Contents of the file, and the values of the section being read. The latter are discarded if the section is never closed.
    GlueCheckpoint checkpoint;                                          // Contents up to the last complete section
    GlueSetup setup;                                                    // Pending section being read
    std::vector<std::vector<double>> samples;                           // Samples being read
    std::vector<double> objectives;                                     // Objectives being read

    // State of the reader
    std::string section;                                                // Name of the section the current line belongs to, empty between sections
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed
    std::optional<int> iteration;                                       // Iteration of the current samples or results section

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

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending" || key == "BeginSamples" || key == "BeginResults" || key == "BeginEvaluated") {
            section = key.substr(std::string_view("Begin").size());
            iteration = values.empty() ? std::nullopt : ParseInt(values[0]);
            setup = GlueSetup{};
            samples.clear();
            objectives.clear();
            valid = true;

        // End of the pending section, which replaces the setup. The search continues, so it is no longer finished.
        } else if (key == "EndPending" && section == "Pending") {
            if (!valid) { return std::nullopt; }
            checkpoint.setup = std::move(setup);
            checkpoint.status = GlueCheckpointStatus::Pending;
            started = true;
            section.clear();

        // End of the samples, which are now waiting for their results. They replace any samples that were given up when the search was resumed.
        } else if (key == "EndSamples" && section == "Samples") {
            if (!started || !valid || iteration != checkpoint.iterations + 1) { return std::nullopt; }
            checkpoint.numGenerated += std::ssize(samples);
            checkpoint.waiting = std::move(samples);
            section.clear();

        // End of the results. There must be one objective for every waiting sample.
        } else if (key == "EndResults" && section == "Results") {
            if (!valid || iteration != checkpoint.iterations + 1 || objectives.empty() || objectives.size() != checkpoint.waiting.size()) {
                return std::nullopt;
            }

            // The iteration is finished, so move its samples to the solved samples
            checkpoint.samples.insert(checkpoint.samples.end(), checkpoint.waiting.begin(), checkpoint.waiting.end());
            checkpoint.objectives.insert(checkpoint.objectives.end(), objectives.begin(), objectives.end());
            checkpoint.waiting.clear();
            checkpoint.iterations++;
            section.clear();

        // End of the search, followed by the completion marker
        } else if (key == "EndEvaluated" && section == "Evaluated") {
            checkpoint.status = GlueCheckpointStatus::Evaluated;
            section.clear();
        } else if (key == "Complete" && section.empty()) {
            // The marker only counts after the final result
            if (checkpoint.status == GlueCheckpointStatus::Evaluated) { checkpoint.status = GlueCheckpointStatus::Complete; }

        // Values of the pending section
        } else if (section == "Pending") {
            valid = valid && ReadPendingValue(key, values, setup);

        // Values of the samples section. Each sample has its index, then one value per parameter.
        } else if (section == "Samples") {
            const bool indexed = key == "Sample" && IsNextIndex(values, samples.size());
            std::optional<std::vector<double>> sample = indexed ? ParseDoubles(values.subspan(1)) : std::nullopt;
            valid = valid && sample && sample->size() == checkpoint.setup.parameterNames.size();
            if (valid) { samples.push_back(std::move(*sample)); }

        // Values of the results section. Each objective has the index of its sample, then its value.
        } else if (section == "Results") {
            const bool indexed = key == "Objective" && values.size() == 2 && IsNextIndex(values, objectives.size());
            const std::optional<double> objective = indexed ? ParseDouble(values[1]) : std::nullopt;
            valid = valid && objective.has_value();
            if (valid) { objectives.push_back(*objective); }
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
void GLUE::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2("GLUE", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Checkpoint the start of the search
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
SkipRandomNumbers()

Skips the random numbers that were used to generate the samples of the previous run. The random sequence starts again from the seed when OSTRICH is started, so
without this a resumed search would draw the samples of the previous run a second time and count them twice.
**************************************************************************************************************************************************************/
void GLUE::SkipRandomNumbers(long long numGenerated) {

    // GenerateSample() uses one random number for each parameter
    const long long numbersUsed = numGenerated * m_pParamGroup->GetNumParams();
    for (long long entryNumber = 0; entryNumber < numbersUsed; entryNumber++) {
        MyRand();
    }
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- All settings take their values from the current input file. The retained samples are selected again from every solved sample, so a new number of behavioral
  samples, threshold or set of bounds gives the same selection as if it had been used from the start.
- Solved samples outside the current parameter bounds are not retained, but still count towards the sample budget.
- Interrupted samples are solved first. If any of them is outside the current bounds, new samples are generated instead.
Nothing is written to the checkpoint if there is nothing left to solve.
**************************************************************************************************************************************************************/
void GLUE::RestoreCheckpoint(GlueCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} after iteration {} ({})", checkpoint.file.filename().string(), checkpoint.iterations,
                             CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const GlueSetup& previous = checkpoint.setup;                       // Setup of the previous run
    const GlueSetup current = DescribeSetup();                          // Setup in the input file

    // The parameters must be the same, in the same order, for the samples to have the same meaning
    if (previous.parameterNames != current.parameterNames) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (previous.samplesPerIteration != current.samplesPerIteration) {
        note(std::format("SamplesPerIter changed from {} to {}", previous.samplesPerIteration, current.samplesPerIteration));
    }
    if (previous.numDesired != current.numDesired) {
        note(std::format("NumBehavioral changed from {} to {}", previous.numDesired, current.numDesired));
    }

    // Settings that decide when the search ends
    if (previous.maxSamples != current.maxSamples) {
        note(std::format("MaxSamples changed from {} to {}", previous.maxSamples, current.maxSamples));
    }
    if (previous.threshold != current.threshold) {
        note(std::format("Threshold changed from {} to {}", previous.threshold, current.threshold));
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
    m_CurIter = checkpoint.iterations;
    m_NumSamples = std::ssize(checkpoint.samples);
    SkipRandomNumbers(checkpoint.numGenerated);

    // Keep the solved samples that are inside the current bounds. The bounds may also have changed in an earlier run, so this is always checked.
    std::vector<std::vector<double>> samples;
    std::vector<double> objectives;
    for (std::size_t entrySample = 0; entrySample < checkpoint.samples.size(); entrySample++) {
        if (IsInsideBounds(checkpoint.samples[entrySample])) {
            samples.push_back(checkpoint.samples[entrySample]);
            objectives.push_back(checkpoint.objectives[entrySample]);
        }
    }

    // Report the effect of new bounds
    if (boundsChanged) {
        note(std::format("{} of {} solved samples are inside the new bounds", samples.size(), checkpoint.samples.size()));
    }

    // Select the retained samples, and set the best solution
    UpdateBehavioral(samples, objectives);

    // Solve the interrupted samples first, unless new bounds exclude any of them
    m_Samples = std::move(checkpoint.waiting);
    for (const std::vector<double>& sample : m_Samples) {
        if (!IsInsideBounds(sample)) {
            m_Samples.clear();
            note("The interrupted samples are not all inside the new bounds, so new samples will be generated");
            break;
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the search resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedIteration = m_CurIter;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointEvaluated = (checkpoint.status != GlueCheckpointStatus::Pending);
    m_bCheckpointComplete = (checkpoint.status == GlueCheckpointStatus::Complete);

    // Checkpoint the current setup, if the search continues
    if (!IsSearchFinished()) {
        WriteCheckpointPending();
    }
}

/**************************************************************************************************************************************************************
IsSearchFinished()

Returns true if the desired number of behavioral samples has been found, or the sample budget has been consumed.
**************************************************************************************************************************************************************/
bool GLUE::IsSearchFinished(void) {
    return m_NumFound == m_NumDesired || m_NumSamples >= m_MaxSamples;
}

/**************************************************************************************************************************************************************
EvaluateIteration()

Solves a batch of samples, revises the retained samples, and records and checkpoints the iteration. New samples are generated unless samples from an
interrupted iteration are waiting. The record is skipped if the interrupted iteration was already recorded.
**************************************************************************************************************************************************************/
void GLUE::EvaluateIteration(void) {

    // Samples are only waiting if they were restored from a checkpoint
    const bool restored = !m_Samples.empty();

    if (!restored) {
        // Generate the batch of random samples, and checkpoint them before they are solved
        for (int entrySample = 0; entrySample < m_SamplesPerIter; entrySample++) {
            m_Samples.push_back(GenerateSample());
        }
        WriteCheckpointSamples();
    }

    // Evaluate the batch. This is dispatched across all available MPI workers by the base class.
    const int solvesBefore = m_NumSolves;
    std::vector<double> objectives(m_Samples.size(), INFINITY);
    ManageSingleObjectiveIterations(m_Samples, 0, m_pParamGroup->GetNumParams(), objectives);

    // Count the solves needed to finish an interrupted iteration, for the ending metrics
    if (restored) {
        m_ResumedSolves = m_NumSolves - solvesBefore;
        m_ResumedSamples = (int)m_Samples.size();
    }

    // Revise the list of retained samples and the best solution, and count the behavioral samples
    UpdateBehavioral(m_Samples, objectives);
    m_CurIter++;
    m_NumSamples += std::ssize(m_Samples);

    // Write the iteration result to the log file
    SetParameterGroup(m_BestAlternative);
    if (!restored || !IsIterationRecorded(m_CurIter)) {
        WriteRecord2(m_CurIter, m_BestObjective, (double)m_NumFound, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }

    // Checkpoint the results. The next iteration needs new samples.
    WriteCheckpointResults(objectives);
    m_Samples.clear();
}

/**************************************************************************************************************************************************************
Optimize()

Approximate the parameter uncertainty using GLUE. Batches of uniformly random samples are generated and solved, and the list of retained samples is
revised after each batch.

The search is checkpointed before and after each batch is solved. When warm starting, the previous model solves are loaded into the cache, the search is
rebuilt from the checkpoint, and samples that were interrupted are solved before the search continues. The cache is only checked if caching is enabled in the
input file; otherwise the interrupted samples are solved again.

The checkpoint file is never deleted. A new analysis (without warm start) stops with an error if a checkpoint file from a previous analysis is present, so that
it is neither overwritten nor mistaken for the checkpoint of the new analysis.
**************************************************************************************************************************************************************/
void GLUE::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<GlueCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadCheckpointFile(CheckpointPath(kSearch));
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable GLUE checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("A checkpoint file from a previous GLUE analysis ({}) was found in {}. To resume that analysis, set OstrichWarmStart to "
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

    // Main loop. Each iteration solves a batch of samples. A finished search that was resumed goes straight past it.
    while (!IsSearchFinished() && !IsQuit()) {
        EvaluateIteration();
    }

    // Mark the end of the analysis, unless a resumed analysis was already finished. A search that the user stopped early can still be resumed.
    if (IsSearchFinished()) {
        if (!m_bCheckpointEvaluated) { WriteCheckpointEvaluated(); }
        if (!m_bCheckpointComplete) { WriteCheckpointComplete(); }
    }

    // Terminate the secondary workers and let them clean up.
    TerminateWorkers();

    // Write algorithm metrics
    SetParameterGroup(m_BestAlternative);
    WriteEndingMetrics();

} /* end Optimize() */

/**************************************************************************************************************************************************************
GenerateSample()

Generate a parameter set by sampling each parameter uniformly within its (transformed) bounds. The sample is passed through the parameter group so that
integer parameters hold the integer values that will be evaluated.
**************************************************************************************************************************************************************/
std::vector<double> GLUE::GenerateSample(void) {

    int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<double> sample;

    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParameter);
        double lwr = temp->GetLowerBoundTransformed();
        double upr = temp->GetUpperBoundTransformed();

        double r = (double)MyRand() / (double)MY_RAND_MAX;
        sample.push_back((r * (upr - lwr)) + lwr);
    }

    // Apply the sample to the parameter group and read back the values (integer parameters are rounded)
    SetParameterGroup(sample);
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        sample[entryParameter] = m_pParamGroup->GetParamPtr(entryParameter)->GetEstimatedValueTransformed();
    }

    return sample;
}

/**************************************************************************************************************************************************************
UpdateBehavioral()

Insert each solved sample into the sorted list of retained samples, if it improves upon a retained sample, and count the number of retained samples that
are behavioral. Samples are processed in the order they were generated; a sample must be strictly better than a retained sample to be inserted ahead of it.
The best solution is set from the first retained sample.
**************************************************************************************************************************************************************/
void GLUE::UpdateBehavioral(const std::vector<std::vector<double>>& samples, const std::vector<double>& objectives) {

    for (size_t entrySample = 0; entrySample < samples.size(); entrySample++) {
        for (int entryRetained = 0; entryRetained < m_NumDesired; entryRetained++) {
            if (objectives[entrySample] < m_Behavioral[entryRetained].objective) {
                // Shift the remainder of the list to make room, discarding the last entry
                for (int entryShift = m_NumDesired - 1; entryShift > entryRetained; entryShift--) {
                    m_Behavioral[entryShift] = m_Behavioral[entryShift - 1];
                }

                // Insert the new entry
                m_Behavioral[entryRetained].objective = objectives[entrySample];
                m_Behavioral[entryRetained].parameters = samples[entrySample];
                break;
            }
        }
    }

    // Count the number of behavioral samples
    m_NumFound = 0;
    for (int entryRetained = 0; entryRetained < m_NumDesired; entryRetained++) {
        if (m_Behavioral[entryRetained].objective < m_Threshold) {
            m_NumFound++;
        }
    }

    // The first retained sample is always the best
    m_BestObjective = m_Behavioral[0].objective;
    m_BestAlternative = m_Behavioral[0].parameters;
}

/**************************************************************************************************************************************************************
IsInsideBounds()

Returns true if every value of a sample is inside the current bounds of its parameter.
**************************************************************************************************************************************************************/
bool GLUE::IsInsideBounds(const std::vector<double>& sample) {

    for (std::size_t entryParameter = 0; entryParameter < sample.size(); entryParameter++) {
        ParameterABC* parameter = m_pParamGroup->GetParamPtr((int)entryParameter);
        const double lwr = parameter->GetLowerBoundTransformed();
        const double upr = parameter->GetUpperBoundTransformed();

        // Rounding can place a sample just past a bound, so allow for a tiny difference
        const double tolerance = 1e-9 * (upr - lwr);
        if (sample[entryParameter] < lwr - tolerance || sample[entryParameter] > upr + tolerance) {
            return false;
        }
    }
    return true;
}

/**************************************************************************************************************************************************************
SetParameterGroup()

Set a parameter set (transformed values) into the parameter group
**************************************************************************************************************************************************************/
void GLUE::SetParameterGroup(std::vector<double> parameters) {

    for (size_t entryParameter = 0; entryParameter < parameters.size(); entryParameter++) {
        m_pParamGroup->GetParamPtr((int)entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out the GLUE setup and the header of the run record
**************************************************************************************************************************************************************/
void GLUE::WriteStartingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Samples Per Iteration   : %d\n", m_SamplesPerIter);
    fprintf(pFile, "Desired Num. Behavioral : %d\n", m_NumDesired);
    fprintf(pFile, "Max Samples             : %lld\n", m_MaxSamples);
    fprintf(pFile, "Behavioral Threshold    : %E\n", m_Threshold);

    // Write the run record header to the file
    fprintf(pFile, "Gen   ");
    fprintf(pFile, "%-12s  ", "Best Value");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Num Found\n");

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out the optimal solution, the algorithm metrics and the retained samples
**************************************************************************************************************************************************************/
void GLUE::WriteEndingMetrics(void) {

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);

    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : Generalized Likelihood Uncertainty Estimation\n");
    fprintf(pFile, "Behavioral Threshold    : %E\n", m_Threshold);
    fprintf(pFile, "Max Samples             : %lld\n", m_MaxSamples);
    fprintf(pFile, "Actual Num. Behavioral  : %d\n", m_NumFound);
    fprintf(pFile, "Desired Num. Behavioral : %d\n", m_NumDesired);
    fprintf(pFile, "Iterations              : %d\n", m_CurIter);
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Iteration the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed after iteration {} ({})\n", m_ResumedIteration,
                                       CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish the interrupted samples. Fewer than the number of samples means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of {} samples solved to complete iteration {}\n", m_ResumedSolves, m_ResumedSamples,
                                m_ResumedIteration + 1);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }
    fprintf(pFile, "\n");

    // Write the retained samples, best first
    fprintf(pFile, "Sample  obj.function  ");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "\n");

    for (int entryRetained = 0; entryRetained < m_NumDesired; entryRetained++) {
        // Skip entries that have not been filled (fewer samples were solved than NumBehavioral)
        if (m_Behavioral[entryRetained].parameters.empty()) { continue; }

        fprintf(pFile, "%-4d  ", entryRetained);
        WritePreciseNumber2(pFile, m_Behavioral[entryRetained].objective);
        fprintf(pFile, "  ");
        SetParameterGroup(m_Behavioral[entryRetained].parameters);
        m_pParamGroup->Write(pFile, WRITE_SCI);
        fprintf(pFile, "\n");
    }

    // Restore the best solution into the parameter group
    SetParameterGroup(m_BestAlternative);

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
GLUE_Program()

Approximate the parameter uncertainty using GLUE.
**************************************************************************************************************************************************************/
void GLUE_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        GLUE* pGLUE = new GLUE();

        // Begin the primary worker operations. This transfers information to the secondary workers and manages the solution process
        pGLUE->Optimize();
    }
    else {
        // This is a secondary worker. Create the secondary worker, telling it to configure from MPI, and start the work
        ModelWorker worker = ModelWorker(true);
        worker.WorkMPI();
    }
} /* end GLUE_Program() */
