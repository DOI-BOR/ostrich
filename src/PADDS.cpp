/**************************************************************************************************************************************************************

The PADDS (Pareto Archived Dynamically Dimensioned Search) algorithm is a multi-objective version of the DDS algorithm (Asadzadeh and Tolson, 2009, 2013).
It was ported to OSTRICH by L. Shawn Matott from a C++ implementation of Mohammadamin Jahanpour (mjahanpo@uwaterloo.ca).

PADDS maintains an archive of non-dominated and dominated solutions. The initial solutions (user-specified and random) are solved together using the MPI
work-farming functionality provided by the Algorithm base class. Each subsequent candidate is generated from a member of the non-dominated archive and
depends on the result of the previous candidate, so the main search solves one candidate at a time. The objectives are the WSSE of each observation group.

---------------------------------------------------------------------------------------------------------------------------------------------------------------
The copyright, disclaimer, and citation given below affects the following list of subroutines:

   bool covers(double* cub, double * regLow);
   bool partCovers(double* cub, double * regUp);
   int containsBoundary(double* cub, double * regLow, int split);
   double getMeasure(double * regLow, double * regUp);
   int isPile(double* cub, double * regLow, double * regUp);
   double getMedian(double * bounds, int size);
   double computeTrellis(double * regLow, double * regUp, double * trellis);
   void stream(double * regionLow, double * regionUp, double ** points, int npoints, int split, double cover);

Copyright (c) 2006 Nicola Beume  This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 2 of the License, or (at your option) any later version. This program is distributed in the
hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details. You should have received a copy of the GNU General Public License along with this program.

This program calculates the dominated hypervolume or S-metric of a set of d-dimensional points (d>=3). Please refer to the following publication for a
description of the algorithm:
   Nicola Beume and Guenter Rudolph. Faster S-Metric Calculation by Considering Dominated Hypervolume as Klee's Measure Problem. In: B. Kovalerchuk (ed.):
   Proceedings of the Second IASTED Conference on Computational Intelligence (CI 2006), pp. 231-236. ACTA Press: Anaheim, 2006.

   Extended version published as: Technical Report of the Collaborative Research Centre 531 'Computational Intelligence', CI-216/06, ISSN 1433-3325.
   University of Dortmund, July 2006.
---------------------------------------------------------------------------------------------------------------------------------------------------------------

**************************************************************************************************************************************************************/

// Include the class header
#include "PADDS.h"

// Include custom classes
#include "WriteUtility2.h"                                              // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <algorithm>                                                    // std::clamp, std::max and std::min
#include <format>                                                       // std::format, for writing checkpoints and messages
#include <fstream>                                                      // std::ifstream and std::ofstream, for the checkpoint file
#include <span>                                                         // std::span, for the values on a checkpoint line
#include <string_view>                                                  // std::string_view, for the checkpoint constants


/**************************************************************************************************************************************************************
Checkpoint constants

The search is a single step, so there is one checkpoint file. Values are written in their shortest round-trip form (FormatRoundTrip) so that a restored search
is identical to the search that was checkpointed.
**************************************************************************************************************************************************************/
namespace {

constexpr int kCheckpointVersion = 1;                                   // Version of the checkpoint file format, checked when reading
constexpr int kSearch = 0;                                              // Number of the only step
constexpr std::string_view kCheckpointExtension = ".txt";               // Extension of the checkpoint file name

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(PaddsCheckpointStatus status) {
    switch (status) {
        case PaddsCheckpointStatus::Pending: return "pending";
        case PaddsCheckpointStatus::Evaluated: return "evaluated";
        case PaddsCheckpointStatus::Complete: return "complete";
    }

    // Not reached, since every status is handled above
    return "unknown";
}

/**************************************************************************************************************************************************************
SelectionMetricKeyword()

Returns the name of a selection metric, as written in the input file.
**************************************************************************************************************************************************************/
std::string_view SelectionMetricKeyword(int selectionMetric) {
    switch (selectionMetric) {
        case 0: return "Random";
        case 1: return "CrowdingDistance";
        case 2: return "EstimatedHyperVolumeContribution";
        default: return "ExactHyperVolumeContribution";                 // The default of the input file
    }
}

} // namespace


/**************************************************************************************************************************************************************
CTOR

Reads the PADDS configuration from the BeginPADDSAlg (or BeginPADDS) block of the OSTRICH input file, and any initial parameter sets from the
BeginInitParams block. Default values are used for any settings that are not specified.
**************************************************************************************************************************************************************/
PADDS::PADDS() {

    ReadConfiguration(std::vector<std::string>{ "BeginPADDSAlg", "BeginPADDS" }, true);

    IncCtorCount();
}

/**************************************************************************************************************************************************************
CTOR

Constructor for derived algorithms (e.g. parallel PADDS), which read their own configuration using ReadConfiguration().
**************************************************************************************************************************************************************/
PADDS::PADDS(bool bReadConfiguration) {

    if (bReadConfiguration) {
        ReadConfiguration(std::vector<std::string>{ "BeginPADDSAlg", "BeginPADDS" }, true);
    }

    IncCtorCount();
}

/**************************************************************************************************************************************************************
ReadConfiguration()

Reads the algorithm configuration from the first of the given blocks that is present in the OSTRICH input file (e.g. "BeginPADDSAlg"; the matching end
tag is formed by replacing "Begin" with "End"). If none are present, the last block name is used and the defaults are kept. Initial parameter sets are
read from the BeginInitParams block if requested.
**************************************************************************************************************************************************************/
void PADDS::ReadConfiguration(std::vector<std::string> blockNames, bool bReadInitParams) {

    FILE* pFile;
    char* line;
    char tmp[DEF_STR_SZ];
    char begin_token[DEF_STR_SZ];
    char end_token[DEF_STR_SZ];
    IroncladString inputFilename = GetInFileName();
    int numberOfParameters = m_pParamGroup->GetNumParams();

    // Read the configuration from the OSTRICH input file
    pFile = fopen(inputFilename, "r");
    if (pFile == NULL) {
        // Couldn't open the file. Use the defaults and log the error.
        sprintf(tmp, "Couldn't open %s config. file. Using Defaults", m_SetupName.c_str());
        LogError(ERR_FILE_IO, tmp);
        return;
    }

    // Accept multiple section headings, in order of precedence
    strcpy(begin_token, blockNames.back().c_str());
    for (size_t entry = 0; entry < blockNames.size(); entry++) {
        rewind(pFile);
        if (CheckToken(pFile, blockNames[entry].c_str(), inputFilename) == true) {
            strcpy(begin_token, blockNames[entry].c_str());
            break;
        }
    }
    sprintf(end_token, "End%s", &begin_token[5]);
    rewind(pFile);

    // Identify the algorithm block within the file
    if (CheckToken(pFile, begin_token, inputFilename) == true) {
        // Identify the end of the algorithm parameter block
        FindToken(pFile, end_token, inputFilename);
        rewind(pFile);

        // Import data starting from the beginning of the block
        FindToken(pFile, begin_token, inputFilename);
        line = GetNxtDataLine(pFile, inputFilename);

        while (strstr(line, end_token) == NULL) {
            if (strstr(line, "PerturbationValue") != NULL) {
                sscanf(line, "%s %lf", tmp, &m_fraction1);
            }
            else if (strstr(line, "MaxIterations") != NULL) {
                sscanf(line, "%s %d", tmp, &m_maxiter);
            }
            else if (strstr(line, "SelectionMetric") != NULL) {
                sscanf(line, "SelectionMetric %s", tmp);

                MyStrLwr(tmp);
                if (strcmp(tmp, "random") == 0) m_Select_metric = 0;
                else if (strcmp(tmp, "crowdingdistance") == 0) m_Select_metric = 1;
                else if (strcmp(tmp, "estimatedhypervolumecontribution") == 0) m_Select_metric = 2;
                else if (strcmp(tmp, "exacthypervolumecontribution") == 0) m_Select_metric = 3;
                else m_Select_metric = 3;
            }

            // Get the next line
            line = GetNxtDataLine(pFile, inputFilename);
        }
    }
    else {
        // The algorithm has been specified but there is no input block. Log an error.
        sprintf(tmp, "Using default %s setup.", m_SetupName.c_str());
        LogError(ERR_FILE_IO, tmp);
    }

    // Read in a list of initial parameter sets
    rewind(pFile);
    if (bReadInitParams && CheckToken(pFile, "BeginInitParams", inputFilename) == true) {
        FindToken(pFile, "EndInitParams", inputFilename);
        rewind(pFile);

        FindToken(pFile, "BeginInitParams", inputFilename);
        line = GetNxtDataLine(pFile, inputFilename);
        while (strstr(line, "EndInitParams") == NULL) {
            // Extract the values, one-by-one, making any necessary conversions
            char* pTok = line;
            std::vector<double> initial;
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                int j = ExtractString(pTok, tmp);
                j = ValidateExtraction(j, entryParameter, numberOfParameters, "PADDS::ReadConfiguration()");
                pTok += j;
                initial.push_back(m_pParamGroup->GetParamPtr(entryParameter)->ConvertInVal(atof(tmp)));
            }
            m_Init.push_back(initial);

            line = GetNxtDataLine(pFile, inputFilename);
        }
    }

    fclose(pFile);
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by PADDS and it's member variables
**************************************************************************************************************************************************************/
void PADDS::Destroy(void) {

    IncDtorCount();
}

/**************************************************************************************************************************************************************
BeginAnalysis()

Validates the configuration, configures the multi-objective solution and the workers, and starts or resumes the search. Either leaves the first candidates to
solve in m_Candidates.

The checkpoint file is never deleted. A new analysis (without warm start) stops with an error if a checkpoint file from a previous analysis is present, so that
it is neither overwritten nor mistaken for the checkpoint of the new analysis.
**************************************************************************************************************************************************************/
void PADDS::BeginAnalysis(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // The workers compute the objectives as the WSSE of each observation group. Other objective functions are not yet supported.
    if (m_ObjFuncId != OBJ_FUNC_WSSE) {
        char msg[DEF_STR_SZ];
        sprintf(msg, "%s requires the WSSE objective function (one objective per observation group).", m_SetupName.c_str());
        LogError(ERR_FILE_IO, msg);
        std::cout << msg << " Exiting the analysis..." << std::endl;
        ExitProgram(1);
    }

    // Validate the configuration
    if (m_maxiter < 1) {
        LogError(ERR_FILE_IO, "Invalid PADDS MaxIterations. Defaulting to 50.");
        m_maxiter = 50;
    }
    if (m_fraction1 <= 0.0 || m_fraction1 > 1.0) {
        LogError(ERR_FILE_IO, "Invalid PADDS PerturbationValue. Defaulting to 0.2.");
        m_fraction1 = 0.2;
    }

    m_num_dec = m_pParamGroup->GetNumParams();
    m_num_objs = m_pObjFunc->CalcMultiObjFunc(NULL, -1);
    m_seed = GetRandomSeed();

    // Lower and upper bounds of the decision variables
    m_S_min.clear();
    m_S_max.clear();
    for (int i = 0; i < m_num_dec; i++) {
        m_S_min.push_back(m_pParamGroup->GetParamPtr(i)->GetLowerBoundTransformed());
        m_S_max.push_back(m_pParamGroup->GetParamPtr(i)->GetUpperBoundTransformed());
    }

    // Configure the multi-objective solution. The number of objectives is also needed to read the previous solves below.
    SetMultiObjective(m_num_objs);

    // Perform initial warm start recovery, if needed
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);
    std::optional<PaddsCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Read the checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadCheckpointFile();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no usable {} checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", m_SetupName, CheckpointPath().string(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide
        StopWithError(std::format("A checkpoint file from a previous {} analysis ({}) was found in {}. To resume that analysis, set OstrichWarmStart to "
                                  "yes. To start a new analysis, move or delete this file first.",
                                  m_SetupName, CheckpointPath().string(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    // Restore the previous search, or start a new one
    if (m_bWarmStart) {
        RestoreCheckpoint(std::move(*checkpoint));
    } else {
        StartAnalysis();
    }
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new search. The output files are started and the initial solutions are created. The initial solutions are solved by Optimize().
**************************************************************************************************************************************************************/
void PADDS::StartAnalysis(void) {

    // Write the information to the primary log file
    WriteSetup2(m_SetupName, m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_num_dec, m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Start the file that records the probability of perturbing each decision variable
    if (FILE* pPnFile = fopen("OstPADDSPn.txt", "w")) {
        fprintf(pPnFile, "EVAL  Pn\n");
        fclose(pPnFile);
    }

    // Create the initial solutions
    m_Candidates = CreateInitialCandidates();

    // Checkpoint the start of the search
    WriteCheckpointPending();
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the search from a checkpoint. The parameters and the objectives must match the current setup, otherwise the analysis stops with an error. Other
differences are reconciled and reported:
- Algorithm settings take their values from the current input file. The perturbation probability follows the current budget, so raising MaxIterations widens
  the search again.
- If the number of processes changed, interrupted candidates are finished as they were, and later batches use the new size.
- If the parameter bounds changed, the search is moved inside them (see ApplyChangedBounds()).
Nothing is written to the checkpoint if there is nothing left to solve and the archives are unchanged.
**************************************************************************************************************************************************************/
void PADDS::RestoreCheckpoint(PaddsCheckpoint checkpoint) {

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters and objectives
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Both must be the same, in the same order, for the archived solutions to have the same meaning
    const std::string fileName = checkpoint.file.filename().string();
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", fileName), ERR_MISMATCH);
    }
    if (checkpoint.objectiveNames != ObjectiveNames()) {
        StopWithError(std::format("The objectives in {} do not match the observation groups in the input file. Warm start requires the same observation "
                                  "groups, in the same order, as the previous analysis.", fileName), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // State of the search
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Start from the last pending section
    m_CurIter = checkpoint.evaluations;
    m_InitialEvaluations = checkpoint.initialEvaluations;
    m_NumDuplicates = checkpoint.duplicates;
    m_dominance_flag = checkpoint.dominanceFlag;
    m_NonDom = std::move(checkpoint.nonDominated);
    m_Dom = std::move(checkpoint.dominated);

    // Add the results solved since then, using the same rules as the search
    for (PaddsSolvedSet& solvedSet : checkpoint.solvedSets) {
        // The first set holds the initial solutions
        if (m_CurIter == 0) { m_InitialEvaluations = static_cast<int>(solvedSet.candidates.size()); }

        for (std::size_t entryCandidate = 0; entryCandidate < solvedSet.candidates.size(); entryCandidate++) {
            AddToArchives(solvedSet.candidates[entryCandidate], solvedSet.objectives[entryCandidate]);
        }
    }
    m_Candidates = std::move(checkpoint.candidates);
    std::cout << std::format("Warm start: resuming from {} after evaluation {} ({})", fileName, m_CurIter, CheckpointStatusName(checkpoint.status))
              << std::endl;

    // Keep how the search resumed, for Optimize() and the ending metrics
    m_bResumed = true;
    m_ResumedEvaluation = m_CurIter;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointEvaluated = (checkpoint.status != PaddsCheckpointStatus::Pending);
    m_bCheckpointComplete = (checkpoint.status == PaddsCheckpointStatus::Complete);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    if (checkpoint.maxIterations != m_maxiter) {
        note(std::format("MaxIterations changed from {} to {}", checkpoint.maxIterations, m_maxiter));
    }
    if (checkpoint.perturbation != m_fraction1) {
        note(std::format("PerturbationValue changed from {} to {}", checkpoint.perturbation, m_fraction1));
    }
    if (checkpoint.selectionMetric != SelectionMetricKeyword(m_Select_metric)) {
        note(std::format("SelectionMetric changed from {} to {}", checkpoint.selectionMetric, SelectionMetricKeyword(m_Select_metric)));
    }

    // Batch size, which follows the number of processes
    if (checkpoint.batchSize != m_BatchSize) {
        note(std::format("Batch size changed from {} to {}", checkpoint.batchSize, m_BatchSize));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Candidates to solve next
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // If the search stopped before its first candidates were checkpointed, create the initial solutions now
    if (m_CurIter == 0 && m_Candidates.empty()) {
        m_Candidates = CreateInitialCandidates();
    }

    // If the budget was lowered, drop the interrupted candidates that no longer fit within it
    const std::size_t remaining = std::max(0, m_maxiter - m_CurIter);
    if (m_Candidates.size() > remaining) {
        m_Candidates.resize(remaining);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    bool boundsChanged = false;                                         // true if any parameter's bounds changed
    for (int entryParameter = 0; entryParameter < m_num_dec; entryParameter++) {
        const double previousLower = checkpoint.lowerBounds[entryParameter];
        const double previousUpper = checkpoint.upperBounds[entryParameter];

        // Report each parameter whose bounds changed
        if (m_S_min[entryParameter] != previousLower || m_S_max[entryParameter] != previousUpper) {
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.parameterNames[entryParameter], previousLower, previousUpper,
                             m_S_min[entryParameter], m_S_max[entryParameter]));
        }
    }

    // Move the search inside the new bounds
    const bool archivesChanged = boundsChanged && ApplyChangedBounds();
    if (archivesChanged) {
        note("Previous solutions outside the new bounds were removed from the archives. Non-dominated ones are moved inside and solved again, as the "
             "budget allows");

        // Record the archive that remains, since it is no longer the last one recorded
        if (!m_NonDom.empty()) {
            WriteArchiveRecord(m_CurIter, static_cast<double>(std::max(0, m_maxiter - m_CurIter)));
        }
    }
    m_ResumedCandidates = static_cast<int>(m_Candidates.size());

    // The selection metric is not checkpointed, since it follows from the archive
    Calc_Z();

    // Checkpoint the reconciled state, if the search continues or its result changed
    if (!m_Candidates.empty() || m_CurIter < m_maxiter || archivesChanged) {
        WriteCheckpointPending();
    }
}

/**************************************************************************************************************************************************************
ApplyChangedBounds()

Moves a restored search inside the current parameter bounds. The interrupted candidates are moved inside them. Archived solutions outside the bounds are no
longer valid, so they are removed, and the archives are rebuilt from the solutions that remain because some may no longer be dominated.

A solution that has to move was never solved at its new position. The non-dominated solutions that were removed are therefore moved inside the bounds and
solved again as the next evaluations, in place of any interrupted candidates. They are limited to the remaining budget, but at least one is solved if the
archive would otherwise be empty. Returns true if any solution was removed.
**************************************************************************************************************************************************************/
bool PADDS::ApplyChangedBounds(void) {

    // Returns a copy of a parameter set, moved inside the current bounds
    const auto clampToBounds = [this](std::vector<double> values) {
        for (int entryParameter = 0; entryParameter < m_num_dec; entryParameter++) {
            values[entryParameter] = std::clamp(values[entryParameter], m_S_min[entryParameter], m_S_max[entryParameter]);
        }
        return values;
    };

    // Move the interrupted candidates inside the bounds
    for (Candidate& candidate : m_Candidates) {
        candidate.X = ApplyParameterGroup(clampToBounds(candidate.X));
    }

    // Separate the solutions that are still inside the bounds. The archives hold the newest solution first, so they are read in reverse to keep the order in
    // which the solutions were found.
    std::vector<Solution> retained;                                     // Solutions inside the bounds, oldest first
    std::vector<Candidate> moved;                                       // Non-dominated solutions that have to move, newest first
    for (const std::vector<Solution>* archive : { &m_Dom, &m_NonDom }) {
        for (auto solution = archive->rbegin(); solution != archive->rend(); ++solution) {
            const std::vector<double> inside = clampToBounds(solution->X);
            if (inside == solution->X) {
                retained.push_back(*solution);
            }
            else if (archive == &m_NonDom) {
                moved.insert(moved.begin(), Candidate{ ApplyParameterGroup(inside), {} });
            }
        }
    }

    // Nothing else changes if every solution is still inside the bounds
    if (retained.size() == m_Dom.size() + m_NonDom.size()) {
        return false;
    }

    // Rebuild the archives from the solutions that remain
    m_NonDom.clear();
    m_Dom.clear();
    for (const Solution& solution : retained) {
        UpdateArchive(solution.X, solution.F);
    }

    // Solve the moved solutions next, within the remaining budget
    if (!moved.empty()) {
        const int minimum = m_NonDom.empty() ? 1 : 0;
        const std::size_t limit = std::max(minimum, m_maxiter - m_CurIter);
        if (moved.size() > limit) { moved.resize(limit); }
        m_Candidates = std::move(moved);
    }
    return true;
}

/**************************************************************************************************************************************************************
Optimize()

Search for the Pareto front using PADDS. Parallel PADDS uses the same procedure, but creates its candidates differently.

The search is checkpointed before and after each set of candidates is solved. When warm starting, the previous model solves are loaded into the cache, the
archives are rebuilt from the checkpoint, and candidates that were interrupted are solved before the search continues. The cache is only checked if caching is
enabled in the input file; otherwise the interrupted candidates are solved again.
**************************************************************************************************************************************************************/
void PADDS::Optimize(void) {

    // Validate the setup, configure the workers, and start or resume the search
    BeginAnalysis();

    // Solve the initial solutions of a new search, or the interrupted candidates of a resumed search
    if (!m_Candidates.empty()) {
        const int solvesBefore = m_NumSolves;
        EvaluateCandidates(m_bResumed);

        // Count the solves that were needed to finish the interrupted candidates, for the ending metrics
        if (m_bResumed) { m_ResumedSolves = m_NumSolves - solvesBefore; }
    }

    // Main loop. A finished search that was resumed without a larger budget goes straight past it.
    bool stopRequested = false;                                         // true if the user asked OSTRICH to stop early
    while (m_CurIter < m_maxiter) {
        if (IsQuit()) {
            stopRequested = true;
            break;
        }

        // Generate the next candidates from the archive, then solve them and update the archive
        m_Candidates = GenerateCandidates();
        EvaluateCandidates(false);
    }

    // Record the final state of the search. A search that was stopped early is left pending, so that it can be resumed.
    if (!m_bCheckpointEvaluated) {
        RecordFinalArchive();
        if (!stopRequested) { WriteCheckpointEvaluated(); }
    }

    // Mark the checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further evaluations
    if (!m_bCheckpointComplete && !stopRequested) {
        WriteCheckpointComplete();
    }

    // Terminate the secondary workers and let them clean up
    TerminateWorkers();

    // Write algorithm metrics
    WriteEndingMetrics();

} /* end Optimize() */

/**************************************************************************************************************************************************************
CreateInitialCandidates()

Creates the initial solutions: the user-specified solutions followed by random solutions. The user-specified solutions count towards the budget (per B. Tolson),
and the random solutions are limited to the remaining budget.
**************************************************************************************************************************************************************/
std::vector<PADDS::Candidate> PADDS::CreateInitialCandidates(void) {

    // Number of user-specified solutions, then the number of random solutions
    const int numInit = std::min(static_cast<int>(m_Init.size()), m_maxiter);
    int its = std::max(5, static_cast<int>(0.005 * m_maxiter));
    its = std::min(its, m_maxiter - numInit);

    // Create the solutions in order. They have no parent solution.
    std::vector<Candidate> candidates;
    for (int i = 0; i < numInit; i++) {
        candidates.push_back(Candidate{ ApplyParameterGroup(m_Init[i]), {} });
    }
    for (int i = 0; i < its; i++) {
        candidates.push_back(Candidate{ RandomSolution(), {} });
    }
    return candidates;
}

/**************************************************************************************************************************************************************
GenerateCandidates()

Generates the next candidate by perturbing a solution from the non-dominated archive. Each candidate depends on the result of the one before it, so only one is
generated at a time.
**************************************************************************************************************************************************************/
std::vector<PADDS::Candidate> PADDS::GenerateCandidates(void) {

    // Position within the DDS search, which begins after the initial solutions
    const int evaluation = m_CurIter - m_InitialEvaluations + 1;
    const int searchEvaluations = m_maxiter - m_InitialEvaluations;

    // Select the solution to perturb
    Solution sbest = SelectParent();

    // DDS perturbation probability, which decreases as the budget is used
    const double Pn = 1 - log10((double)evaluation) / log10((double)searchEvaluations);
    WritePerturbationProbability(evaluation, Pn);

    // Perturb the selected solution. Its objectives are kept, to compare with those of the candidate.
    const Solution stest = PerturbSolution(sbest, Pn);
    return { Candidate{ stest.X, sbest.F } };
}

/**************************************************************************************************************************************************************
RecordFinalArchive()

Writes the final non-dominated archive to the run record, if it was not written after the last evaluation.
**************************************************************************************************************************************************************/
void PADDS::RecordFinalArchive(void) {

    if (!IsIterationRecorded(m_CurIter)) {
        WriteArchiveRecord(m_CurIter, static_cast<double>(std::max(0, m_maxiter - m_CurIter)));
    }
}

/**************************************************************************************************************************************************************
RandomSolution()

Generate a parameter set by sampling each decision variable uniformly within its (transformed) bounds
**************************************************************************************************************************************************************/
std::vector<double> PADDS::RandomSolution(void) {

    std::vector<double> sample;
    for (int j = 0; j < m_num_dec; j++) {
        sample.push_back(m_S_min[j] + (m_S_max[j] - m_S_min[j]) * UniformRandom());
    }
    return ApplyParameterGroup(sample);
}

/**************************************************************************************************************************************************************
SelectParent()

Select the solution to perturb. If the last candidate was dominated by its parent, a non-dominated solution is selected using the selection metric;
otherwise the most recently archived non-dominated solution is used.
**************************************************************************************************************************************************************/
PADDS::Solution PADDS::SelectParent(void) {

    if (m_dominance_flag == -1) {
        return SelectFrom();
    }
    return m_NonDom[0];
}

/**************************************************************************************************************************************************************
PerturbSolution()

Generate a candidate by perturbing each decision variable of the selected solution with probability Pn (at least one variable is perturbed)
**************************************************************************************************************************************************************/
PADDS::Solution PADDS::PerturbSolution(Solution& sbest, double Pn) {

    int dvn_count = 0;
    Solution stest = sbest;

    for (int j = 0; j < m_num_dec; j++) {
        if (UniformRandom() < Pn) {
            dvn_count += 1;
            stest.X[j] = neigh_value_continuous(sbest.X[j], m_S_min[j], m_S_max[j], m_fraction1);
        }
    }
    if (dvn_count == 0) {
        int dec_var = (int)(ceil(m_num_dec * UniformRandom() - 1.00));
        dec_var = std::max(0, std::min(dec_var, m_num_dec - 1));
        stest.X[dec_var] = neigh_value_continuous(sbest.X[dec_var], m_S_min[dec_var], m_S_max[dec_var], m_fraction1);
    }
    stest.X = ApplyParameterGroup(stest.X);

    return stest;
}

/**************************************************************************************************************************************************************
EvaluateCandidates()

Checkpoints the candidates, solves them together, and adds them to the archives in the order they were generated. The non-dominated archive is recorded each
time a new non-dominated solution is found. If checkRecords is true, which is used when interrupted candidates are solved again, an evaluation that was already
recorded before the interruption is not recorded twice.
**************************************************************************************************************************************************************/
void PADDS::EvaluateCandidates(bool checkRecords) {

    // Checkpoint the candidates, so that they can be solved again if the search is interrupted
    WriteCheckpointCandidates();

    // Solve every candidate. Solves found in the cache are not repeated if caching is enabled.
    std::vector<std::vector<double>> samples;
    for (const Candidate& candidate : m_Candidates) {
        samples.push_back(candidate.X);
    }
    const std::vector<std::vector<double>> objectives = Evaluate(samples);

    // The first set holds the initial solutions
    if (m_CurIter == 0) { m_InitialEvaluations = static_cast<int>(m_Candidates.size()); }

    // Add the results to the archives in order
    bool updateMetric = false;                                          // true if the selection metric has to be updated after the set
    for (std::size_t entryCandidate = 0; entryCandidate < m_Candidates.size(); entryCandidate++) {
        Candidate& candidate = m_Candidates[entryCandidate];
        const bool isNonDominated = AddToArchives(candidate, objectives[entryCandidate]);

        // Record the archive, unless it was recorded before the search was interrupted
        if (isNonDominated && (!checkRecords || !IsIterationRecorded(m_CurIter))) {
            WriteArchiveRecord(m_CurIter, static_cast<double>(std::max(0, m_maxiter - m_CurIter)));
        }

        // Update the selection metric. Solutions without a parent only need it once, after the whole set.
        if (candidate.parentF.empty()) {
            updateMetric = true;
        }
        else if (m_dominance_flag != -1) {
            Calc_Z();
        }
    }
    if (updateMetric) { Calc_Z(); }

    // Checkpoint the results, which marks the candidates as finished
    WriteCheckpointResults(objectives);
    m_Candidates.clear();
}

/**************************************************************************************************************************************************************
AddToArchives()

Counts a solved candidate and adds it to the archives. A candidate generated from another solution is first compared with that solution, which sets the dominance
flag, and is discarded if it duplicates a non-dominated solution. Returns true if the candidate is a new non-dominated solution.

This is used both by the search and to rebuild the archives when warm starting, so it writes no output.
**************************************************************************************************************************************************************/
bool PADDS::AddToArchives(Candidate& candidate, std::vector<double> F) {

    m_CurIter++;

    // Initial solutions have no parent, and are only compared with the archive
    if (!candidate.parentF.empty()) {
        if (dominion_status(F, candidate.parentF) == 2) {
            // The parent dominates the candidate, so the next parent is selected using the selection metric
            m_dominance_flag = -1;
        }
        else if (IsDuplicate(F)) {
            // The candidate duplicates a non-dominated solution. Discard it.
            m_dominance_flag = 0;
            m_NumDuplicates++;
            return false;
        }
    }

    // Add the candidate to the dominated or non-dominated archive
    return UpdateArchive(candidate.X, F) == ARCHIVE_NON_DOM;
}

/**************************************************************************************************************************************************************
Evaluate()

Solve a set of parameter sets and return the objectives of each
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> PADDS::Evaluate(std::vector<std::vector<double>> samples) {

    std::vector<std::vector<double>> objectives(samples.size(), std::vector<double>(m_num_objs, INFINITY));
    if (samples.size() > 0) {
        ManageMultiObjectiveIterations(samples, 0, objectives);
    }
    return objectives;
}

/**************************************************************************************************************************************************************
ApplyParameterGroup()

Set a parameter set (transformed values) into the parameter group and read back the values. Integer parameters are rounded, so that the archived values
are the values that will be evaluated.
**************************************************************************************************************************************************************/
std::vector<double> PADDS::ApplyParameterGroup(std::vector<double> parameters) {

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
void PADDS::SetParameterGroup(std::vector<double> parameters) {

    for (size_t entryParameter = 0; entryParameter < parameters.size(); entryParameter++) {
        m_pParamGroup->GetParamPtr((int)entryParameter)->SetEstimatedValueTransformed(parameters[entryParameter]);
    }
}

/**************************************************************************************************************************************************************
UpdateArchive()

Update the dominated and non-dominated archives with the latest solution. A new solution that is not dominated by any non-dominated solution is inserted at
the front of the non-dominated archive, and any non-dominated solutions that it (weakly) dominates are moved to the front of the dominated archive.
Otherwise the new solution is inserted at the front of the dominated archive.
**************************************************************************************************************************************************************/
int PADDS::UpdateArchive(std::vector<double> X, std::vector<double> F) {

    Solution newSolution;
    newSolution.X = X;
    newSolution.F = F;
    newSolution.Z = -999.999;

    // First entry is always non-dominated
    if (m_NonDom.empty() && m_Dom.empty()) {
        m_NonDom.push_back(newSolution);
        return ARCHIVE_NON_DOM;
    }

    // Assume the solution is non-dominated until we discover otherwise
    bool bMarkForInsertion = true;
    std::vector<Solution> remaining;

    // Compare against the current list of non-dominated solutions
    for (size_t entry = 0; entry < m_NonDom.size(); entry++) {
        Solution& current = m_NonDom[entry];

        // Does the new solution dominate the existing solution?
        bool bDominates = true;
        for (int i = 0; i < m_num_objs; i++) {
            if (current.F[i] < F[i]) {
                bDominates = false;
                break;
            }
        }

        // Is the new solution dominated by the existing solution?
        bool bIsDominated = false;
        if (bDominates == false) {
            bIsDominated = true;
            for (int i = 0; i < m_num_objs; i++) {
                if (F[i] < current.F[i]) {
                    bIsDominated = false;
                    break;
                }
            }
        }

        if (bDominates == true) {
            // Existing solution is dominated. Move it to the front of the dominated list.
            m_Dom.insert(m_Dom.begin(), current);
        }
        else {
            // Keep the existing solution
            remaining.push_back(current);

            // New solution is dominated. Make note so that it is not inserted into the list of non-dominated solutions.
            if (bIsDominated == true) {
                bMarkForInsertion = false;
            }
        }
    }
    m_NonDom = remaining;

    // Insert the new solution
    if (bMarkForInsertion == true) {
        m_NonDom.insert(m_NonDom.begin(), newSolution);
        return ARCHIVE_NON_DOM;
    }
    else {
        m_Dom.insert(m_Dom.begin(), newSolution);
        return ARCHIVE_DOM;
    }
}

/**************************************************************************************************************************************************************
IsDuplicate()

Check whether a non-dominated solution has exactly the same objectives
**************************************************************************************************************************************************************/
bool PADDS::IsDuplicate(std::vector<double>& F) {

    for (size_t entry = 0; entry < m_NonDom.size(); entry++) {
        if (m_NonDom[entry].F == F) {
            return true;
        }
    }
    return false;
}

/**************************************************************************************************************************************************************
dominion_status()

Determine the dominance relationship between two solutions. Returns 1 if F1 is no worse than F2 in every objective, 2 if F2 is no worse than F1 in every
objective (and F1 is worse in at least one), and 0 otherwise.
**************************************************************************************************************************************************************/
int PADDS::dominion_status(std::vector<double>& F1, std::vector<double>& F2) {

    bool bFirst = true;
    for (int i = 0; i < m_num_objs; i++) {
        if (F1[i] > F2[i]) {
            bFirst = false;
            break;
        }
    }
    if (bFirst) {
        return 1;
    }

    for (int i = 0; i < m_num_objs; i++) {
        if (F1[i] < F2[i]) {
            return 0;
        }
    }
    return 2;
}

/**************************************************************************************************************************************************************
SelectFrom()

Select a non-dominated solution with a probability proportional to its selection metric
**************************************************************************************************************************************************************/
PADDS::Solution PADDS::SelectFrom(void) {

    int archive_size = (int)m_NonDom.size();
    std::vector<double> z_cum(archive_size, 0.0);
    for (int i = 0; i < archive_size; i++) {
        if (i == 0) {
            z_cum[i] = m_NonDom[i].Z;
        }
        else {
            z_cum[i] = z_cum[i - 1] + m_NonDom[i].Z;
        }
    }

    double t = UniformRandom() * z_cum[archive_size - 1];

    int ii = 0;
    for (int i = 0; i < archive_size; i++) {
        if (z_cum[i] >= t) {
            ii = i;
            break;
        }
    }

    return m_NonDom[ii];
}

/**************************************************************************************************************************************************************
SortArchive()

Sort a list of indices into the non-dominated archive by the given objective (or by Z if whichObj == -1)
**************************************************************************************************************************************************************/
void PADDS::SortArchive(std::vector<int>& order, int whichObj) {

    int size = (int)order.size();
    for (int i = 0; i < size; i++) {
        for (int j = (i + 1); j < size; j++) {
            double F1, F2;
            if (whichObj == -1) {
                F1 = m_NonDom[order[i]].Z;
                F2 = m_NonDom[order[j]].Z;
            }
            else {
                F1 = m_NonDom[order[i]].F[whichObj];
                F2 = m_NonDom[order[j]].F[whichObj];
            }
            if (F2 < F1) {
                std::swap(order[i], order[j]);
            }
        }
    }
}

/**************************************************************************************************************************************************************
Calc_Z()

Compute the selection metric (Z) of each non-dominated solution
**************************************************************************************************************************************************************/
void PADDS::Calc_Z(void) {

    int archive_size = (int)m_NonDom.size();
    if (archive_size == 0) {
        return;
    }

    // Indices into the non-dominated archive, in archive order. These are sorted in place below.
    std::vector<int> pSorted(archive_size);
    for (int i = 0; i < archive_size; i++) {
        pSorted[i] = i;
    }

    switch (m_Select_metric) {
        case 0: { // Random
            for (int i = 0; i < archive_size; i++) {
                m_NonDom[i].Z = 1.0;
            }
            break;
        }
        case 1: { // Crowding distance
            for (int i = 0; i < archive_size; i++) {
                m_NonDom[i].Z = 0.0;
            }
            for (int obj = 0; obj < m_num_objs; obj++) {
                SortArchive(pSorted, obj);

                for (int i = 1; i < archive_size - 1; i++) {
                    double F0 = m_NonDom[pSorted[0]].F[obj];
                    double F1 = m_NonDom[pSorted[i - 1]].F[obj];
                    double F2 = m_NonDom[pSorted[i + 1]].F[obj];
                    double F4 = m_NonDom[pSorted[archive_size - 1]].F[obj];
                    m_NonDom[pSorted[i]].Z += fabs(F1 - F2) / fabs(F0 - F4);
                }

                if (archive_size > 1)
                    m_NonDom[pSorted[0]].Z = m_NonDom[pSorted[1]].Z;
                if (archive_size > 2)
                    m_NonDom[pSorted[archive_size - 1]].Z = m_NonDom[pSorted[archive_size - 2]].Z;
            }
            break;
        }
        case 2: { // Hypervolume contribution (Monte Carlo estimate)
            for (int i = 0; i < archive_size; i++) {
                m_NonDom[pSorted[i]].Z = 0;
            }

            // Define the boundaries
            std::vector<double> f_low_bound(m_num_objs), f_high_bound(m_num_objs);
            for (int i = 0; i < m_num_objs; i++) {
                SortArchive(pSorted, i);
                f_low_bound[i] = m_NonDom[pSorted[0]].F[i];
                f_high_bound[i] = m_NonDom[pSorted[archive_size - 1]].F[i];
            }

            // Prepare the Monte Carlo points
            int dots_num = 100;
            std::vector<std::vector<double>> mc_points(dots_num, std::vector<double>(m_num_objs));
            for (int i = 0; i < dots_num; i++) {
                for (int j = 0; j < m_num_objs; j++) {
                    mc_points[i][j] = f_low_bound[j] + (f_high_bound[j] - f_low_bound[j]) * UniformRandom();
                }
            }

            for (int i = 0; i < dots_num; i++) {
                int jj = archive_size;
                bool any_good = false;

                for (int j = 0; j < archive_size; j++) {
                    if (dominion_status(m_NonDom[pSorted[j]].F, mc_points[i]) == 1) {
                        jj = j;
                        any_good = true;
                        break;
                    }
                }

                if (any_good == true) {
                    for (int k = jj + 1; k < archive_size; k++) {
                        if (dominion_status(m_NonDom[pSorted[k]].F, mc_points[i]) == 1) {
                            // This point means nothing, go to the next point
                            any_good = false;
                            break;
                        }
                    }
                }

                // This point is only dominated by archive[jj]
                if (any_good == true) {
                    m_NonDom[pSorted[jj]].Z += 1.00;
                }
            }

            // Normalize Z
            double best_z = 0.00;
            for (int i = 0; i < archive_size; i++) {
                m_NonDom[pSorted[i]].Z = (m_NonDom[pSorted[i]].Z / (double)dots_num);
                if (m_NonDom[pSorted[i]].Z > best_z) {
                    best_z = m_NonDom[pSorted[i]].Z;
                }
            }
            for (int i = 0; i < archive_size; i++) {
                if (m_NonDom[pSorted[i]].Z == 0) {
                    m_NonDom[pSorted[i]].Z = 0.5 * best_z;
                }
            }
            break;
        }
        case 3: { // Hypervolume contribution (exact)
            int dataNumber = archive_size;
            int dimension = m_num_objs;

            std::vector<double> refPoint(dimension);
            for (int i = 0; i < dimension; i++) {
                SortArchive(pSorted, i);
                refPoint[i] = 1.00001 * (m_NonDom[pSorted[archive_size - 1]].F[i]);
            }

            // Hypervolume of the archive
            std::vector<std::vector<double>> pointsStore(dataNumber);
            std::vector<double*> pointsInitial(dataNumber);
            for (int i = 0; i < dataNumber; i++) {
                pointsStore[i] = m_NonDom[pSorted[i]].F;
                pointsInitial[i] = pointsStore[i].data();
            }
            double HyperVolume = HV(dataNumber, dimension, refPoint.data(), pointsInitial.data());

            // Contribution of each solution: the hypervolume lost when the solution is left out
            double best_z = 0;
            for (int i = 0; i < dataNumber; i++) {
                std::vector<double*> pointsInitial_sub;
                for (int j = 0; j < dataNumber; j++) {
                    if (j != i) {
                        pointsInitial_sub.push_back(pointsStore[j].data());
                    }
                }

                m_NonDom[pSorted[i]].Z = HyperVolume - HV(dataNumber - 1, dimension, refPoint.data(), pointsInitial_sub.data());

                if (m_NonDom[pSorted[i]].Z > best_z) {
                    best_z = m_NonDom[pSorted[i]].Z;
                }
            }

            // Taking care of the edges
            for (int i = 0; i < dimension; i++) {
                SortArchive(pSorted, i);
                m_NonDom[pSorted[0]].Z = best_z;
                m_NonDom[pSorted[archive_size - 1]].Z = best_z;
            }
            break;
        }
    }
}

/**************************************************************************************************************************************************************
neigh_value_continuous()

Perturb a decision variable using a normal distribution with a standard deviation of r times the variable range. Values outside of the bounds are
reflected or set to the bound with equal probability.
**************************************************************************************************************************************************************/
double PADDS::neigh_value_continuous(double s, double s_min, double s_max, double r) {

    double s_range = s_max - s_min;
    double snew = s + GaussRandom() * r * s_range;
    double P_Abs_or_Ref = UniformRandom();

    if (snew < s_min) {
        if (P_Abs_or_Ref <= 0.5) {
            snew = s_min + (s_min - snew);
        }
        else {
            snew = s_min;
        }
        if (snew > s_max) {
            snew = s_min;
        }
    }
    else if (snew > s_max) {
        if (P_Abs_or_Ref <= 0.5) {
            snew = s_max - (snew - s_max);
        }
        else {
            snew = s_max;
        }
        if (snew < s_min) {
            snew = s_max;
        }
    }
    return snew;
}

/**************************************************************************************************************************************************************
HV()

Hypervolume calculation.
**************************************************************************************************************************************************************/
double PADDS::HV(int data_n, int dim_n, double* ref, double** points) {

    int i, j;
    int dataNumber = data_n;

    // Set global
    m_dimension = dim_n;

    double** pointsInitial = new double* [dataNumber];
    for (int n = 0; n < dataNumber; n++) {
        pointsInitial[n] = new double[dim_n];
        for (int i = 0; i < dim_n; i++) {
            pointsInitial[n][i] = points[n][i];
        }
    }
    double* refPoint = new double[dim_n];
    for (i = 0; i < dim_n; i++) {
        refPoint[i] = ref[i];
    }

    // Initialize volume
    m_volume = 0.0;
    // Sqrt of dataNumber
    m_dSqrtDataNumber = sqrt((double)dataNumber);

    // Initialize region
    double* regionLow = new double[dim_n - 1];
    double* regionUp = new double[dim_n - 1];
    for (j = 0; j < dim_n - 1; j++) {
        // Determine minimal j coordinate
        double min = NEARLY_HUGE;
        for (i = 0; i < dataNumber; i++) {
            if (pointsInitial[i][j] < min) {
                min = pointsInitial[i][j];
            }
        }
        regionLow[j] = min;
        regionUp[j] = refPoint[j];
    }

    // Sort pointList according to d-th dimension
    SortPoints(pointsInitial, dataNumber, dim_n - 1);

    // Call stream initially
    stream(regionLow, regionUp, pointsInitial, dataNumber, 0, refPoint[m_dimension - 1]);

    for (int n = 0; n < dataNumber; n++) {
        delete[] pointsInitial[n];
    }
    delete[] pointsInitial;
    delete[] refPoint;
    delete[] regionLow;
    delete[] regionUp;

    return m_volume;
}

/**************************************************************************************************************************************************************
SortPoints()

Sort the array based on the which index.
**************************************************************************************************************************************************************/
void PADDS::SortPoints(double** X, int size, int which) {

    for (int i = 0; i < size; i++) {
        for (int j = (i + 1); j < size; j++) {
            if (X[j][which] < X[i][which]) {
                double* pTmp = X[i];
                X[i] = X[j];
                X[j] = pTmp;
            }
        }
    }
}

/**************************************************************************************************************************************************************
bool_vec_to_ulong()

Convert bitwise array of bools into equivalent integer: bit[0]*2^0 + bit[1]*2^1 + bit[2]*2^2 ...
**************************************************************************************************************************************************************/
int PADDS::bool_vec_to_ulong(bool* pB, int size) {

    int sum = 0;
    for (int i = 0; i < size; i++) {
        sum += (int)(pB[i] * pow((double)2, i));
    }
    return sum;
}

/**************************************************************************************************************************************************************
ulong_to_bool_vec()

Convert integer into equivalent bitwise array of bools.
**************************************************************************************************************************************************************/
void PADDS::ulong_to_bool_vec(int val, bool* pB, int size) {

    int mask = 1;
    for (int i = 0; i < size; i++) {
        pB[i] = ((mask & val) != 0);
        mask = mask << 1;
    }
}

/**************************************************************************************************************************************************************
covers()
**************************************************************************************************************************************************************/
bool PADDS::covers(double* cub, double* regLow) {

    for (int i_hvc = 0; i_hvc < m_dimension - 1; i_hvc++) {
        if (cub[i_hvc] > regLow[i_hvc]) {
            return false;
        }
    }
    return true;
}

/**************************************************************************************************************************************************************
partCovers()
**************************************************************************************************************************************************************/
bool PADDS::partCovers(double* cub, double* regUp) {

    for (int i_hvc = 0; i_hvc < m_dimension - 1; i_hvc++) {
        if (cub[i_hvc] >= regUp[i_hvc]) {
            return false;
        }
    }
    return true;
}

/**************************************************************************************************************************************************************
containsBoundary()
**************************************************************************************************************************************************************/
int PADDS::containsBoundary(double* cub, double* regLow, int split) {

    // Condition only checked for split>0
    if (regLow[split] >= cub[split]) {
        // Boundary in dimension split not contained in region, thus boundary is no candidate for the splitting line
        return -1;
    }
    else {
        for (int j_hvc = 0; j_hvc < split; j_hvc++) {
            if (regLow[j_hvc] < cub[j_hvc]) {
                // Boundary contained in region
                return 1;
            }
        }
    }
    // No boundary contained in region
    return 0;
}

/**************************************************************************************************************************************************************
getMeasure()
**************************************************************************************************************************************************************/
double PADDS::getMeasure(double* regLow, double* regUp) {

    double vol_hvc = 1.0;
    for (int i_hvc = 0; i_hvc < m_dimension - 1; i_hvc++) {
        vol_hvc *= (regUp[i_hvc] - regLow[i_hvc]);
    }
    return vol_hvc;
}

/**************************************************************************************************************************************************************
isPile()
**************************************************************************************************************************************************************/
int PADDS::isPile(double* cub, double* regLow, double* regUp) {

    int pile_hvc = m_dimension;

    // Check all dimensions of the node
    for (int k_hvc = 0; k_hvc < m_dimension - 1; k_hvc++) {
        // k-boundary of the node's region contained in the cuboid?
        if (cub[k_hvc] > regLow[k_hvc]) {
            if (pile_hvc != m_dimension) {
                // Second dimension occured that is not completely covered ==> cuboid is no pile
                return -1;
            }
            pile_hvc = k_hvc;
        }
    }

    // Region in only one dimension not completly covered ==> cuboid is a pile
    return pile_hvc;
}

/**************************************************************************************************************************************************************
computeTrellis()
**************************************************************************************************************************************************************/
double PADDS::computeTrellis(double* regLow, double* regUp, double* trellis) {

    int i_hvc, j_hvc;
    double vol_hvc = 0.0;
    double summand_hvc = 0.0;
    int numberSummands_hvc = 0;
    bool* bitvector_hvc = new bool[m_dimension];

    // Calculate number of summands
    bool* nSummands = new bool[m_dimension];
    for (i_hvc = 0; i_hvc < m_dimension; i_hvc++) {
        nSummands[i_hvc] = (i_hvc < m_dimension - 1);
    }
    numberSummands_hvc = bool_vec_to_ulong(nSummands, m_dimension);

    double* valueTrellis = new double[m_dimension - 1];
    double* valueRegion = new double[m_dimension - 1];
    for (i_hvc = 0; i_hvc < m_dimension - 1; i_hvc++) {
        valueTrellis[i_hvc] = trellis[i_hvc] - regUp[i_hvc];
    }
    for (i_hvc = 0; i_hvc < m_dimension - 1; i_hvc++) {
        valueRegion[i_hvc] = regUp[i_hvc] - regLow[i_hvc];
    }

    double* dTemp = new double[numberSummands_hvc / 2 + 1];

    // Sum
    for (i_hvc = 1; i_hvc <= numberSummands_hvc / 2; i_hvc++) {
        // TODO Warning: dimension-1 <= 16 is assumed
        ulong_to_bool_vec(i_hvc, bitvector_hvc, m_dimension);

        // Construct summand. 0: take factor from region, 1: take factor from cuboid
        summand_hvc = 1.0;
        for (j_hvc = 0; j_hvc < m_dimension - 2; j_hvc++) {
            if (bitvector_hvc[j_hvc]) {
                summand_hvc *= valueTrellis[j_hvc];
            }
            else {
                summand_hvc *= valueRegion[j_hvc];
            }
        }
        summand_hvc *= valueRegion[m_dimension - 2];

        // Determine sign of summand
        vol_hvc -= summand_hvc;
        dTemp[i_hvc] = -summand_hvc;
    }

    ulong_to_bool_vec(i_hvc, bitvector_hvc, m_dimension);

    summand_hvc = 1.0;
    for (j_hvc = 0; j_hvc < m_dimension - 1; j_hvc++) {
        if (bitvector_hvc[j_hvc]) {
            summand_hvc *= valueTrellis[j_hvc];
        }
        else {
            summand_hvc *= valueRegion[j_hvc];
        }
    }
    vol_hvc -= summand_hvc;

    for (i_hvc = 1; i_hvc <= numberSummands_hvc / 2; i_hvc++) {
        summand_hvc = dTemp[i_hvc];
        summand_hvc *= regUp[m_dimension - 2] - trellis[m_dimension - 2];
        summand_hvc /= valueRegion[m_dimension - 2];
        vol_hvc -= summand_hvc;
    }

    delete[] valueTrellis;
    delete[] valueRegion;
    delete[] dTemp;
    delete[] bitvector_hvc;
    delete[] nSummands;

    return vol_hvc;
}

/**************************************************************************************************************************************************************
getMedian()

Return median of the list of boundaries considered as a set
**************************************************************************************************************************************************************/
double PADDS::getMedian(double* bounds, int size) {

    // Do not filter duplicates
    if (size == 1) {
        return bounds[0];
    }
    else if (size == 2) {
        return bounds[1];
    }

    std::vector<double> pSort(bounds, bounds + size);
    for (int i = 0; i < size; i++) {
        for (int j = i + 1; j < size; j++) {
            if (pSort[j] < pSort[i]) {
                std::swap(pSort[i], pSort[j]);
            }
        }
    }

    return pSort[size / 2];
}

/**************************************************************************************************************************************************************
stream()

Recursive calculation of hypervolume
**************************************************************************************************************************************************************/
void PADDS::stream(double* regionLow, double* regionUp, double** points, int npoints, int split, double cover) {

    //--- init --------------------------------------------------------------//
    double coverOld_hvc = cover;
    unsigned int coverIndex_hvc = 0;
    int c_hvc;

    //--- cover -------------------------------------------------------------//

    // Identify first covering cuboid
    double dMeasure = getMeasure(regionLow, regionUp);
    while (cover == coverOld_hvc && coverIndex_hvc < (unsigned int)npoints) {
        if (covers(points[coverIndex_hvc], regionLow)) {
            // New cover value
            cover = points[coverIndex_hvc][m_dimension - 1];
            m_volume += dMeasure * (coverOld_hvc - cover);
        }
        else coverIndex_hvc++;
    }

    // coverIndex shall be the index of the first point in points which is ignored in the remaining process. It may occur that that some points in front
    // of coverIndex have the same d-th coordinate as the point at coverIndex. These points must be discarded and therefore the following loop checks for
    // these points and reduces coverIndex if necessary.
    for (c_hvc = coverIndex_hvc; c_hvc > 0; c_hvc--) {
        if (points[c_hvc - 1][m_dimension - 1] == cover) {
            coverIndex_hvc--;
        }
    }

    // Abort if points is empty
    if (coverIndex_hvc == 0) {
        return;
    }
    // Note: in the remainder points is only considered to index coverIndex

    //--- allPiles  ---------------------------------------------------------//

    bool allPiles = true;
    unsigned int iii;

    std::vector<int> piles_hvc(coverIndex_hvc);
    for (iii = 0; iii < coverIndex_hvc; iii++) {
        piles_hvc[iii] = isPile(points[iii], regionLow, regionUp);
        if (piles_hvc[iii] == -1) {
            allPiles = false;
            break;
        }
    }

    // trellis[i] contains the values of the minimal i-coordinate of the i-piles. If there is no i-pile the default value is the upper bound of the region.
    // The 1-dimensional KMP of the i-piles is: reg[1][i] - trellis[i]
    if (allPiles) { // sweep

        // Initialize trellis with region's upper bound
        std::vector<double> trellis(regionUp, regionUp + (m_dimension - 1));

        double current = 0.0;
        double next = 0.0;
        iii = 0;
        do { // while(next != coverNew)
            current = points[iii][m_dimension - 1];
            do { // while(next == current)
                if (points[iii][piles_hvc[iii]] < trellis[piles_hvc[iii]]) {
                    trellis[piles_hvc[iii]] = points[iii][piles_hvc[iii]];
                }
                iii++; // index of next point
                if (iii < coverIndex_hvc) {
                    next = points[iii][m_dimension - 1];
                }
                else {
                    next = cover;
                }

            } while (next == current);
            m_volume += computeTrellis(regionLow, regionUp, trellis.data()) * (next - current);
        } while (next != cover);
    }
    //--- split -------------------------------------------------------------//
    // Inner node of partition tree
    else {
        double bound = -1.0;
        int boundaries_size = 0;
        int noBoundaries_size = 0;
        std::vector<double> boundaries(coverIndex_hvc);
        std::vector<double> noBoundaries(coverIndex_hvc);

        do {
            for (iii = 0; iii < coverIndex_hvc; iii++) {
                int contained = containsBoundary(points[iii], regionLow, split);
                if (contained == 1) {
                    boundaries[boundaries_size] = points[iii][split];
                    boundaries_size++;
                }
                else if (contained == 0) {
                    noBoundaries[noBoundaries_size] = points[iii][split];
                    noBoundaries_size++;
                }
            }

            if (boundaries_size > 0) {
                bound = getMedian(boundaries.data(), boundaries_size);
            }
            else if (noBoundaries_size > m_dSqrtDataNumber) {
                bound = getMedian(noBoundaries.data(), noBoundaries_size);
            }
            else {
                split++;
            }
        } while (bound == -1.0);

        double dLast;
        int pointsChild_size = 0;
        std::vector<double*> pointsChild(coverIndex_hvc);

        // Left child: reduce maxPoint
        dLast = regionUp[split];
        regionUp[split] = bound;
        for (iii = 0; iii < coverIndex_hvc; iii++) {
            if (partCovers(points[iii], regionUp)) {
                pointsChild[pointsChild_size] = points[iii];
                pointsChild_size++;
            }
        }
        if (pointsChild_size > 0) {
            stream(regionLow, regionUp, pointsChild.data(), pointsChild_size, split, cover);
        }

        // Right child: increase minPoint
        pointsChild_size = 0;

        regionUp[split] = dLast;
        dLast = regionLow[split];
        regionLow[split] = bound;
        for (iii = 0; iii < coverIndex_hvc; iii++) {
            if (partCovers(points[iii], regionUp)) {
                pointsChild[pointsChild_size] = points[iii];
                pointsChild_size++;
            }
        }
        if (pointsChild_size > 0) {
            stream(regionLow, regionUp, pointsChild.data(), pointsChild_size, split, cover);
        }
        regionLow[split] = dLast;
    }
}

/**************************************************************************************************************************************************************
CheckpointStem()

Returns the stem of the checkpoint file name. PADDS and parallel PADDS use different names, so that neither resumes from the checkpoint of the other.
**************************************************************************************************************************************************************/
std::string PADDS::CheckpointStem(void) {
    return std::format("Ost{}Search_", m_CheckpointName);
}

/**************************************************************************************************************************************************************
CheckpointHeader()

Returns the first keyword of the checkpoint file, which identifies its format.
**************************************************************************************************************************************************************/
std::string PADDS::CheckpointHeader(void) {
    return std::format("Ostrich{}Checkpoint", m_CheckpointName);
}

/**************************************************************************************************************************************************************
CheckpointPath()

Returns the path of the checkpoint file.
**************************************************************************************************************************************************************/
std::filesystem::path PADDS::CheckpointPath(void) {
    return NumberedFilePath(CheckpointStem(), kSearch, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if the checkpoint file of a search is in the working directory.
**************************************************************************************************************************************************************/
bool PADDS::CheckpointsExist(void) {
    return !ListNumberedFiles(CheckpointStem(), kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
ObjectiveNames()

Returns the observation group of each objective, in the order used by every solution. The checkpoint records these names so that a warm start can confirm that
the objectives have not changed.
**************************************************************************************************************************************************************/
std::vector<std::string> PADDS::ObjectiveNames(void) {

    std::vector<std::string> names;
    for (int entryObjective = 0; entryObjective < m_num_objs; entryObjective++) {
        names.emplace_back(m_pObsGroup->GetGroup(entryObjective));
    }
    return names;
}

/**************************************************************************************************************************************************************
AppendToCheckpoint()

Appends a section to the checkpoint file. The section starts on a new line, in case an interrupted update left a partial line at the end of the file. A
checkpoint is not required to continue the search, so a failure is logged and the search carries on. Returns true if the section was written.
**************************************************************************************************************************************************************/
bool PADDS::AppendToCheckpoint(const std::string& section) {

    // Write the whole section at once, then close the file so that it is on disk before any model is solved
    std::ofstream file(CheckpointPath(), std::ios::out | std::ios::app);
    file << '\n' << section;
    file.close();

    // Report a file that could not be opened or written
    if (!file) {
        LogError(ERR_FILE_IO, std::format("Unable to update the {} checkpoint {}", m_SetupName, CheckpointPath().string()).c_str());
        return false;
    }
    return true;
}

/**************************************************************************************************************************************************************
Checkpoint writing helpers

These format the parts of the checkpoint that are used by more than one section.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
FormatNames()

Returns a keyword followed by a list of names, as one line.
**************************************************************************************************************************************************************/
std::string FormatNames(std::string_view keyword, const std::vector<std::string>& names) {

    std::string line(keyword);
    for (const std::string& name : names) {
        line += " " + name;
    }
    return line + "\n";
}

/**************************************************************************************************************************************************************
FormatArchive()

Returns the solutions of an archive, one per line in archive order. Each line holds the keyword, the index of the solution, its objectives and its parameters.
**************************************************************************************************************************************************************/
std::string FormatArchive(std::string_view keyword, const std::vector<PaddsSolution>& archive) {

    std::string text;
    for (std::size_t entry = 0; entry < archive.size(); entry++) {
        text += std::format("{} {} {} {}\n", keyword, entry, FormatRoundTrip(archive[entry].F), FormatRoundTrip(archive[entry].X));
    }
    return text;
}

} // namespace


/**************************************************************************************************************************************************************
WriteCheckpointPending()

Writes the settings of the analysis, the parameters with their bounds, the objectives, and the state of the search. This is written once when the search starts,
which creates the file, and once each time the search is resumed. When reading, the last pending section replaces the state built up before it. The section ends
with EndPending; a section without it is ignored.
**************************************************************************************************************************************************************/
void PADDS::WriteCheckpointPending(void) {

    // A new file starts by identifying the file format and the step
    std::string text;
    if (!CheckpointsExist()) {
        text += std::format("{} {}\n", CheckpointHeader(), kCheckpointVersion);
        text += std::format("Search {}\n", kSearch);
    }
    text += "BeginPending\n";

    // Settings of the analysis, using the same keywords as the input file
    text += std::format("MaxIterations {}\n", m_maxiter);
    text += std::format("PerturbationValue {}\n", m_fraction1);
    text += std::format("SelectionMetric {}\n", SelectionMetricKeyword(m_Select_metric));

    // The batch size is set by the number of processes, not by the input file. PADDS solves one candidate at a time and does not use it.
    if (m_BatchSize > 0) {
        text += std::format("BatchSize {}\n", m_BatchSize);
    }

    // Parameters with their bounds, then the objectives, in the order used by the solutions
    text += FormatNames("Parameters", ParameterNames());
    text += "LowerBounds " + FormatRoundTrip(m_S_min) + "\n";
    text += "UpperBounds " + FormatRoundTrip(m_S_max) + "\n";
    text += FormatNames("Objectives", ObjectiveNames());

    // State of the search
    text += std::format("Evaluations {}\n", m_CurIter);
    text += std::format("InitialEvaluations {}\n", m_InitialEvaluations);
    text += std::format("Duplicates {}\n", m_NumDuplicates);
    text += std::format("DominanceFlag {}\n", m_dominance_flag);

    // Archives, which are empty before the first evaluation
    text += FormatArchive("NonDominated", m_NonDom);
    text += FormatArchive("Dominated", m_Dom);
    text += "EndPending\n";
    AppendToCheckpoint(text);

    // The search is under way, so it is no longer marked as finished
    m_bCheckpointEvaluated = false;
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointCandidates()

Appends the candidates that are about to be solved. The section is numbered with the evaluation of its first candidate. A candidate generated from another
solution is followed by the objectives of that solution, which are needed to process its result.
**************************************************************************************************************************************************************/
void PADDS::WriteCheckpointCandidates(void) {

    // Number the section by its first evaluation
    std::string text = std::format("BeginCandidates {}\n", m_CurIter + 1);

    // Write each candidate, identified by its index in the set
    for (std::size_t entryCandidate = 0; entryCandidate < m_Candidates.size(); entryCandidate++) {
        const Candidate& candidate = m_Candidates[entryCandidate];
        text += std::format("Candidate {} {}\n", entryCandidate, FormatRoundTrip(candidate.X));

        // Initial solutions have no parent
        if (!candidate.parentF.empty()) {
            text += std::format("Parent {} {}\n", entryCandidate, FormatRoundTrip(candidate.parentF));
        }
    }

    // Close the section, which marks the candidates as usable
    text += "EndCandidates\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointResults()

Appends the objectives of the candidates, once they have been solved and recorded. The archives are not written, since they follow from the objectives.
**************************************************************************************************************************************************************/
void PADDS::WriteCheckpointResults(const std::vector<std::vector<double>>& objectives) {

    // Number the section by its first evaluation, to match the candidates. The evaluations have already been counted.
    std::string text = std::format("BeginResults {}\n", m_CurIter - static_cast<int>(objectives.size()) + 1);

    // Write the objectives of each candidate on their own line, identified by the index of the candidate
    for (std::size_t entryCandidate = 0; entryCandidate < objectives.size(); entryCandidate++) {
        text += std::format("Objectives {} {}\n", entryCandidate, FormatRoundTrip(objectives[entryCandidate]));
    }

    // Close the section, which marks the candidates as finished
    text += "EndResults\n";
    AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the final result of the search, once the search has ended and been recorded.
**************************************************************************************************************************************************************/
void PADDS::WriteCheckpointEvaluated(void) {

    // The non-dominated solutions are written for the reader's benefit; when resuming they are rebuilt from the results
    std::string text = "BeginEvaluated\n";
    text += std::format("Evaluations {}\n", m_CurIter);
    text += FormatArchive("NonDominated", m_NonDom);
    text += "EndEvaluated\n";

    // Remember that the result is in the file
    m_bCheckpointEvaluated = AppendToCheckpoint(text);
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker, once the analysis has ended.
**************************************************************************************************************************************************************/
void PADDS::WriteCheckpointComplete(void) {
    m_bCheckpointComplete = AppendToCheckpoint("Complete\n");
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of the checkpoint file, given the values that follow its keyword. They report values that are malformed.
**************************************************************************************************************************************************************/
namespace {

/**************************************************************************************************************************************************************
ReadIndexedValues()

Reads a line that holds an index followed by numbers. Lines are written in order, so the index must be the expected one. Returns nothing if the index is not the
expected one, if there are not the expected number of values, or if any value is not a number.
**************************************************************************************************************************************************************/
std::optional<std::vector<double>> ReadIndexedValues(std::span<const std::string> values, std::size_t expectedIndex, std::size_t expectedCount) {

    // Check the index and the number of values before converting them
    if (values.size() != expectedCount + 1 || ParseInt(values[0]) != static_cast<int>(expectedIndex)) {
        return std::nullopt;
    }
    return ParseDoubles(values.subspan(1));
}

/**************************************************************************************************************************************************************
ReadArchivedSolution()

Reads a line that holds an archived solution, and adds it to the archive. The parameter and objective names come first in the pending section, so the number of
values is known. Returns false if the line is malformed.
**************************************************************************************************************************************************************/
bool ReadArchivedSolution(std::span<const std::string> values, const PaddsCheckpoint& checkpoint, std::vector<PaddsSolution>& archive) {

    // The objectives come first, followed by the parameters
    const std::size_t numberOfObjectives = checkpoint.objectiveNames.size();
    const std::size_t numberOfValues = numberOfObjectives + checkpoint.parameterNames.size();
    const std::optional<std::vector<double>> numbers = ReadIndexedValues(values, archive.size(), numberOfValues);
    if (!numbers) { return false; }

    // Separate the objectives and the parameters
    PaddsSolution solution;
    solution.F.assign(numbers->begin(), numbers->begin() + numberOfObjectives);
    solution.X.assign(numbers->begin() + numberOfObjectives, numbers->end());
    archive.push_back(std::move(solution));
    return true;
}

/**************************************************************************************************************************************************************
ReadPendingValue()

Reads a line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
**************************************************************************************************************************************************************/
bool ReadPendingValue(const std::string& key, std::span<const std::string> values, PaddsCheckpoint& checkpoint) {

    // Names are kept as text
    if (key == "Parameters" || key == "Objectives") {
        std::vector<std::string>& names = (key == "Parameters") ? checkpoint.parameterNames : checkpoint.objectiveNames;
        names.assign(values.begin(), values.end());
        return !names.empty();
    }
    if (key == "SelectionMetric") {
        checkpoint.selectionMetric = values.empty() ? "" : values[0];
        return !values.empty();
    }

    // Bounds hold one value per parameter
    if (key == "LowerBounds" || key == "UpperBounds") {
        std::optional<std::vector<double>> bounds = ParseDoubles(values);
        if (!bounds) { return false; }
        ((key == "LowerBounds") ? checkpoint.lowerBounds : checkpoint.upperBounds) = std::move(*bounds);
        return true;
    }

    // Archived solutions
    if (key == "NonDominated") { return ReadArchivedSolution(values, checkpoint, checkpoint.nonDominated); }
    if (key == "Dominated") { return ReadArchivedSolution(values, checkpoint, checkpoint.dominated); }

    // The perturbation value is the only other line that is not a whole number
    if (key == "PerturbationValue") {
        const std::optional<double> value = values.empty() ? std::nullopt : ParseDouble(values[0]);
        checkpoint.perturbation = value.value_or(0.0);
        return value.has_value();
    }

    // All other lines hold a single whole number
    const std::optional<int> value = values.empty() ? std::nullopt : ParseInt(values[0]);
    if (!value) { return false; }

    // Settings of the analysis
    if (key == "MaxIterations") { checkpoint.maxIterations = *value; }
    else if (key == "BatchSize") { checkpoint.batchSize = *value; }

    // State of the search
    else if (key == "Evaluations") { checkpoint.evaluations = *value; }
    else if (key == "InitialEvaluations") { checkpoint.initialEvaluations = *value; }
    else if (key == "Duplicates") { checkpoint.duplicates = *value; }
    else if (key == "DominanceFlag") { checkpoint.dominanceFlag = *value; }

    // The keyword is not part of the pending section
    else { return false; }
    return true;
}

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads the checkpoint file. The state in the last pending section is returned with the results that follow it, which RestoreCheckpoint() adds to the archives.
Returns nothing if the file is not a checkpoint of this version, has no complete pending section, or is inconsistent.

A section only takes effect once its end line is read, so a section that was interrupted while it was being written is ignored.
**************************************************************************************************************************************************************/
std::optional<PaddsCheckpoint> PADDS::ReadCheckpointFile(void) {

    // Open the file
    std::ifstream file(CheckpointPath());
    if (!file) { return std::nullopt; }

    // Sections of the file
    enum class Section { None, Pending, Candidates, Results, Evaluated };

    // The checkpoint being read, and the values of the current section. The values are discarded if the section is never closed.
    PaddsCheckpoint checkpoint;                                         // Contents up to the last complete section
    PaddsCheckpoint pending;                                            // Pending section being read
    std::vector<PaddsCandidate> candidates;                             // Candidates being read
    std::vector<std::vector<double>> objectives;                        // Objectives being read

    // State of the reader
    Section section = Section::None;                                    // Section the current line belongs to
    int version = 0;                                                    // Version of the file format
    int evaluations = 0;                                                // Number of evaluations with results so far
    bool started = false;                                               // true once a pending section has been read
    bool valid = true;                                                  // false if any line of the current section was malformed
    std::optional<int> firstEvaluation;                                 // Evaluation number of the current candidates or results section

    // Read the file one line at a time
    const std::string header = CheckpointHeader();
    for (std::string line; std::getline(file, line);) {

        // Split the line into its keyword and values, skipping blank lines
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.empty()) { continue; }
        const std::string& key = tokens[0];
        const std::span<const std::string> values = std::span(tokens).subspan(1);

        // File identification. An unreadable version is left as zero and rejected below.
        if (key == header) {
            version = values.empty() ? 0 : ParseInt(values[0]).value_or(0);

        // Start of a section. Anything left from an earlier section that was not closed is discarded.
        } else if (key == "BeginPending") {
            section = Section::Pending;
            pending = PaddsCheckpoint{};
            valid = true;
        } else if (key == "BeginCandidates" || key == "BeginResults") {
            section = (key == "BeginCandidates") ? Section::Candidates : Section::Results;
            firstEvaluation = values.empty() ? std::nullopt : ParseInt(values[0]);
            candidates.clear();
            objectives.clear();
            valid = true;
        } else if (key == "BeginEvaluated") {
            section = Section::Evaluated;                               // The result is rebuilt from the objectives, so its lines are not needed
            valid = true;

        // End of the pending section, which replaces everything read so far
        } else if (key == "EndPending" && section == Section::Pending) {
            // The bounds must hold one value per parameter, and there must be at least one parameter and one objective
            const std::size_t numberOfParameters = pending.parameterNames.size();
            if (!valid || numberOfParameters == 0 || pending.objectiveNames.empty() || pending.lowerBounds.size() != numberOfParameters ||
                pending.upperBounds.size() != numberOfParameters) {
                return std::nullopt;
            }
            checkpoint = std::move(pending);
            evaluations = checkpoint.evaluations;
            started = true;
            section = Section::None;

        // End of the candidates, which are now waiting for their results
        } else if (key == "EndCandidates" && section == Section::Candidates) {
            if (!started || !valid || firstEvaluation != evaluations + 1) { return std::nullopt; }
            checkpoint.candidates = candidates;
            section = Section::None;

        // End of the results. There must be a line of objectives for every waiting candidate.
        } else if (key == "EndResults" && section == Section::Results) {
            if (!valid || firstEvaluation != evaluations + 1 || objectives.size() != checkpoint.candidates.size()) { return std::nullopt; }

            // The candidates are finished
            evaluations += static_cast<int>(objectives.size());
            checkpoint.solvedSets.push_back(PaddsSolvedSet{ std::move(checkpoint.candidates), objectives });
            checkpoint.candidates.clear();
            section = Section::None;

        // End of the search, followed by the completion marker
        } else if (key == "EndEvaluated" && section == Section::Evaluated) {
            checkpoint.status = PaddsCheckpointStatus::Evaluated;
            section = Section::None;
        } else if (key == "Complete" && section == Section::None) {
            // The marker only counts after the final result
            if (checkpoint.status == PaddsCheckpointStatus::Evaluated) { checkpoint.status = PaddsCheckpointStatus::Complete; }

        // Values of the pending section
        } else if (section == Section::Pending) {
            valid = valid && ReadPendingValue(key, values, pending);

        // Values of the candidates section
        } else if (section == Section::Candidates) {
            if (key == "Candidate") {
                // The parameters of the next candidate
                std::optional<std::vector<double>> parameters = ReadIndexedValues(values, candidates.size(), checkpoint.parameterNames.size());
                valid = valid && parameters;
                if (valid) { candidates.push_back(PaddsCandidate{ std::move(*parameters), {} }); }
            } else {
                // The objectives of the solution that the last candidate was generated from
                valid = valid && key == "Parent" && !candidates.empty();
                std::optional<std::vector<double>> parent;
                if (valid) { parent = ReadIndexedValues(values, candidates.size() - 1, checkpoint.objectiveNames.size()); }
                valid = valid && parent;
                if (valid) { candidates.back().parentF = std::move(*parent); }
            }

        // Values of the results section
        } else if (section == Section::Results) {
            // The objectives of the next candidate
            std::optional<std::vector<double>> result = ReadIndexedValues(values, objectives.size(), checkpoint.objectiveNames.size());
            valid = valid && key == "Objectives" && result;
            if (valid) { objectives.push_back(std::move(*result)); }
        }

        // Any other line is part of the final result, or was left by an interrupted update, and is ignored
    }

    // The file must be this version of the format, with a complete pending section
    if (version != kCheckpointVersion || !started) { return std::nullopt; }

    // Return the checkpoint to the calling function
    checkpoint.file = CheckpointPath();
    return checkpoint;
}

/**************************************************************************************************************************************************************
WritePerturbationProbability()

Appends the perturbation probability of a search evaluation to OstPADDSPn.txt.
**************************************************************************************************************************************************************/
void PADDS::WritePerturbationProbability(int evaluation, double Pn) {

    if (FILE* pPnFile = fopen("OstPADDSPn.txt", "a")) {
        fprintf(pPnFile, "%04d  %E\n", evaluation, Pn);
        fclose(pPnFile);
    }
}

/**************************************************************************************************************************************************************
GetSelectionMetricString()

Get the description of the selection metric
**************************************************************************************************************************************************************/
const char* PADDS::GetSelectionMetricString(void) {

    if (m_Select_metric == 0) return "random";
    else if (m_Select_metric == 1) return "crowding distance";
    else if (m_Select_metric == 2) return "estimated hypervolume contribution";
    else if (m_Select_metric == 3) return "exact hypervolume contribution";
    return "unknown";
}

/**************************************************************************************************************************************************************
WriteHeader()

Write the column names: one objective per observation group, followed by the parameters
**************************************************************************************************************************************************************/
void PADDS::WriteHeader(FILE* pFile, const char* pAfter) {

    for (int entryObjective = 0; entryObjective < m_num_objs; entryObjective++) {
        fprintf(pFile, "obj.%-10s  ", m_pObsGroup->GetGroup(entryObjective));
    }
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "%s\n", pAfter);
}

/**************************************************************************************************************************************************************
WriteSolution()

Write the objectives and parameters of a solution (without a line ending)
**************************************************************************************************************************************************************/
void PADDS::WriteSolution(FILE* pFile, Solution& solution) {

    for (int entryObjective = 0; entryObjective < m_num_objs; entryObjective++) {
        fprintf(pFile, "%E  ", solution.F[entryObjective]);
    }
    SetParameterGroup(solution.X);
    m_pParamGroup->Write(pFile, WRITE_SCI);
}

/**************************************************************************************************************************************************************
WriteArchiveRecord()

Write the non-dominated archive to the run record (OstOutput0.txt), the console and OstNonDomSolutions0.txt
**************************************************************************************************************************************************************/
void PADDS::WriteArchiveRecord(int iter, double remaining) {

    FILE* pFiles[2];
    pFiles[0] = fopen("OstOutput0.txt", "a");
    pFiles[1] = stdout;

    for (FILE* pFile : pFiles) {
        fprintf(pFile, "\n");
        for (size_t entry = 0; entry < m_NonDom.size(); entry++) {
            fprintf(pFile, "%-4d  ", iter);
            WriteSolution(pFile, m_NonDom[entry]);
            fprintf(pFile, "%E\n", remaining);
        }
    }
    fclose(pFiles[0]);

    // The current non-dominated solutions
    FILE* pFile = fopen("OstNonDomSolutions0.txt", "w");
    fprintf(pFile, "gen   ");
    WriteHeader(pFile, "trials remaining");
    for (size_t entry = 0; entry < m_NonDom.size(); entry++) {
        fprintf(pFile, "%-4d  ", iter);
        WriteSolution(pFile, m_NonDom[entry]);
        fprintf(pFile, "%E\n", remaining);
    }
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteArchives()

Write the final non-dominated and dominated archives
**************************************************************************************************************************************************************/
void PADDS::WriteArchives(FILE* pFile) {

    fprintf(pFile, "\nNon-Dominated Solutions\n");
    WriteHeader(pFile, "");
    for (size_t entry = 0; entry < m_NonDom.size(); entry++) {
        WriteSolution(pFile, m_NonDom[entry]);
        fprintf(pFile, "\n");
    }

    fprintf(pFile, "\nDominated Solutions\n");
    WriteHeader(pFile, "");
    for (size_t entry = 0; entry < m_Dom.size(); entry++) {
        WriteSolution(pFile, m_Dom[entry]);
        fprintf(pFile, "\n");
    }

    fprintf(pFile, "\nNumber of Non-Dominated Solutions : %d\n", (int)m_NonDom.size());
    fprintf(pFile, "\nNumber of Dominated Solutions     : %d\n", (int)m_Dom.size());
}

/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out the PADDS setup and the header of the run record
**************************************************************************************************************************************************************/
void PADDS::WriteStartingMetrics(void) {

    FILE* pFile = fopen("OstOutput0.txt", "a");

    fprintf(pFile, "Max Iterations          : %d\n", m_maxiter);
    fprintf(pFile, "Perturbation Value      : %lf\n", m_fraction1);
    fprintf(pFile, "Selection Metric        : %s\n", GetSelectionMetricString());
    fprintf(pFile, "Num Objectives          : %d\n", m_num_objs);
    fprintf(pFile, "Initial Param. Sets     : %d\n", (int)m_Init.size());
    if (m_BatchSize > 0) {
        fprintf(pFile, "Batch Size              : %d\n", m_BatchSize);
    }

    fprintf(pFile, "gen   ");
    WriteHeader(pFile, "trials remaining");

    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out the final archives and the algorithm metrics
**************************************************************************************************************************************************************/
void PADDS::WriteEndingMetrics(void) {

    // Final archives, to the run record and the console
    FILE* pFile = fopen("OstOutput0.txt", "a");
    WriteArchives(pFile);
    WriteArchives(stdout);

    // Algorithm metrics
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : %s\n", m_AlgorithmName.c_str());
    fprintf(pFile, "Max Iterations          : %d\n", m_maxiter);
    fprintf(pFile, "Actual Iterations       : %d\n", m_CurIter);
    fprintf(pFile, "Num Decision Variables  : %d\n", m_num_dec);
    fprintf(pFile, "Num Objectives          : %d\n", m_num_objs);
    fprintf(pFile, "Random Seed             : %u\n", m_seed);
    fprintf(pFile, "Perturbation Value      : %lf\n", m_fraction1);
    fprintf(pFile, "Non-Dominated Solutions : %d\n", (int)m_NonDom.size());
    fprintf(pFile, "Dominated Solutions     : %d\n", (int)m_Dom.size());
    fprintf(pFile, "Duplicates Discarded    : %d\n", m_NumDuplicates);
    fprintf(pFile, "Selection Metric        : %s\n", GetSelectionMetricString());
    if (m_BatchSize > 0) {
        fprintf(pFile, "Batch Size              : %d\n", m_BatchSize);
    }
    fprintf(pFile, "Total Evals             : %d\n", m_NumSolves);

    // Describe how the search resumed, if it was warm started
    if (m_bResumed) {
        // Evaluation the search resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed after evaluation {} ({})\n", m_ResumedEvaluation, CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to finish the interrupted candidates. Fewer than the number of candidates means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of {} candidates solved to finish the interrupted evaluations\n", m_ResumedSolves,
                                m_ResumedCandidates);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& warmStartNote : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", warmStartNote);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    fclose(pFile);
}

/**************************************************************************************************************************************************************
PADDS_Program()

Search for the Pareto front using PADDS.
**************************************************************************************************************************************************************/
void PADDS_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        PADDS* pPADDS = new PADDS();

        // Begin the primary worker operations. This transfers information to the secondary workers and manages the solution process
        pPADDS->Optimize();
    }
    else {
        // This is a secondary worker. Create the secondary worker, telling it to configure from MPI, and start the work
        ModelWorker worker = ModelWorker(true);
        worker.WorkMPI();
    }
} /* end PADDS_Program() */
