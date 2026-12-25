/**************************************************************************************************************************************************************

Parallel PADDS (Pareto Archived Dynamically Dimensioned Search). This is the parallel version of the PADDS multi-objective algorithm, and shares the PADDS
archive, selection metric, hypervolume and warm start checkpoint functions.

The pre-refactor implementation was asynchronous: each worker was sent a new candidate as soon as it returned a result. The Algorithm base class solves
sets of alternatives using a blocking batch call, so this version is synchronous. Candidates are generated in batches (one per available worker) from the
current archive, solved concurrently, and then added to the archive in the order they were generated. Each candidate is compared against the solution it
was generated from.

**************************************************************************************************************************************************************/

// Include the class header
#include "ParaPADDS.h"

// Include C++ classes
#include <algorithm>                                                    // std::max and std::min

/**************************************************************************************************************************************************************
CTOR

Reads the parallel PADDS configuration. The first block found is used, in order of precedence: BeginParallelPADDSAlg, BeginParallelPADDS,
BeginParaPADDSAlg, BeginParaPADDS, BeginPADDSAlg, BeginPADDS.
**************************************************************************************************************************************************************/
ParaPADDS::ParaPADDS() : PADDS(false) {

    m_SetupName = "ParaPADDS";
    m_CheckpointName = "ParaPadds";
    m_AlgorithmName = "ParaPADDS - Parallel Pareto Archived Dynamically Dimensioned Search";

    ReadConfiguration(std::vector<std::string>{ "BeginParallelPADDSAlg", "BeginParallelPADDS", "BeginParaPADDSAlg", "BeginParaPADDS",
                                                "BeginPADDSAlg", "BeginPADDS" }, false);
}

/**************************************************************************************************************************************************************
Optimize()

Search for the Pareto front using parallel PADDS. The search, and its checkpoints, are managed by PADDS::Optimize(), which calls the functions below to create
the candidates.
**************************************************************************************************************************************************************/
void ParaPADDS::Optimize(void) {

    // Number of candidates solved together: one per secondary worker, plus one if solving on the primary
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);
    m_BatchSize = std::max(1, (numberOfMpiProcesses - 1) + (m_bSolveOnPrimary ? 1 : 0));

    // Search for the Pareto front, then write the objectives of the non-dominated solutions
    PADDS::Optimize();
    WriteFrontObjectives();

} /* end Optimize() */

/**************************************************************************************************************************************************************
CreateInitialCandidates()

Creates the random initial solutions: at least one per worker, limited to the budget.
**************************************************************************************************************************************************************/
std::vector<PADDS::Candidate> ParaPADDS::CreateInitialCandidates(void) {

    // Number of initial solutions
    int its = std::max(m_BatchSize, static_cast<int>(0.005 * m_maxiter));
    its = std::min(its, m_maxiter);

    // Create the solutions in order. They have no parent solution.
    std::vector<Candidate> candidates;
    for (int i = 0; i < its; i++) {
        candidates.push_back(Candidate{ RandomSolution(), {} });
    }
    return candidates;
}

/**************************************************************************************************************************************************************
GenerateCandidates()

Generates a batch of candidates by perturbing solutions from the current non-dominated archive. The batch has one candidate per worker, limited to the budget.
**************************************************************************************************************************************************************/
std::vector<PADDS::Candidate> ParaPADDS::GenerateCandidates(void) {

    // Position within the DDS search, which begins after the initial solutions
    const int eval = m_CurIter - m_InitialEvaluations;                  // Number of search evaluations completed
    const int iLeft = m_maxiter - m_InitialEvaluations;                 // Number of search evaluations in the budget
    const int numberOfFullPerturbations = 2 * m_BatchSize;              // Evaluations that perturb every decision variable

    // DDS perturbation probability. Every decision variable is perturbed for the first evaluations, then the probability decreases as the budget is used.
    double Pn = 0.00;
    if (eval <= numberOfFullPerturbations) {
        Pn = 1.00;
    }
    else if (iLeft - numberOfFullPerturbations > 1) {
        Pn = 1.0 - log((double)(eval - numberOfFullPerturbations)) / log((double)(iLeft - numberOfFullPerturbations));
    }

    // Generate the batch from the current archive
    const int batchSize = std::min(m_BatchSize, iLeft - eval);
    std::vector<Candidate> candidates;
    for (int k = 0; k < batchSize; k++) {
        // Perturb the selected solution. Its objectives are kept, to compare with those of the candidate.
        Solution sbest = SelectParent();
        const Solution stest = PerturbSolution(sbest, Pn);
        candidates.push_back(Candidate{ stest.X, sbest.F });

        // Record the probability
        WritePerturbationProbability(eval + k + 1, Pn);
    }
    return candidates;
}

/**************************************************************************************************************************************************************
RecordFinalArchive()

Does nothing. Parallel PADDS only records the archive when a new non-dominated solution is found, so the last record already holds the final archive.
**************************************************************************************************************************************************************/
void ParaPADDS::RecordFinalArchive(void) {
}

/**************************************************************************************************************************************************************
WriteFrontObjectives()

Write the objectives of the non-dominated solutions to c_results.txt (tab-separated, one solution per line)
**************************************************************************************************************************************************************/
void ParaPADDS::WriteFrontObjectives(void) {

    FILE* pFile = fopen("c_results.txt", "w");
    for (size_t entry = 0; entry < m_NonDom.size(); entry++) {
        for (int j = 0; j < m_num_objs - 1; j++) {
            fprintf(pFile, "%E\t", m_NonDom[entry].F[j]);
        }
        fprintf(pFile, "%E\n", m_NonDom[entry].F[m_num_objs - 1]);
    }
    fclose(pFile);
}

/**************************************************************************************************************************************************************
PARA_PADDS_Program()

Search for the Pareto front using parallel PADDS.
**************************************************************************************************************************************************************/
void PARA_PADDS_Program(int argC, StringType argV[]) {

    // Get the rank of the process
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Determine behavior based on the rank
    if (rank == 0) {
        // This is the primary worker. Setup the algorithm and call the processing routine
        ParaPADDS* pParaPADDS = new ParaPADDS();

        // Begin the primary worker operations. This transfers information to the secondary workers and manages the solution process
        pParaPADDS->Optimize();
    }
    else {
        // This is a secondary worker. Create the secondary worker, telling it to configure from MPI, and start the work
        ModelWorker worker = ModelWorker(true);
        worker.WorkMPI();
    }
} /* end PARA_PADDS_Program() */
