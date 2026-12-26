#ifndef SCEUA_H
#define SCEUA_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <string.h>
#include <stdlib.h>

// Include C++ classes
#include <filesystem>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "ParameterGroup.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The search is checkpointed to one file per shuffling loop, OstSceLoop_<n>.txt. Loop 0 solves the initial point and the initial population.
- A pending section holds the setup and the state at the start of the loop.
- A results section is added after each point, or population, is solved.
- An evaluated section is added once the loop is finished and recorded, and a completion marker once the analysis ends.
- If the population then converges and is generated again, its results and another evaluated section are added to the same file.
The points of a loop follow from its starting state, the random number sequence and the results so far. A warm start therefore repeats the steps of an
interrupted loop with the saved results, which leads to the first point that was not solved.
**************************************************************************************************************************************************************/

// Progress of the loop held in a checkpoint file
enum class SceCheckpointStatus {
    Pending,                                                                // Loop started, but not finished
    Evaluated,                                                              // Loop finished and recorded
    Complete                                                                // Analysis finished after this loop
};

// Points that are solved together, with their objectives
struct SceBatch {
    int solves = 0;                                                         // Number of model solves made for the points
    std::vector<std::vector<double>> points;                                // Parameter values of each point (transformed)
    std::vector<double> objectives;                                         // Objective of each point
};

// Setup of the analysis. The names used in the FORTRAN implementation are given in brackets.
struct SceSetup {
    // Limits and stopping criteria
    int budget = 0;                                                         // Maximum number of trials (MAXN)
    int loopStagnation = 0;                                                 // Loops in which the best objective must change (KSTOP)
    double pctChange = 0.0;                                                 // Fraction by which the best objective must change (PCENTO)
    double popConvergence = 0.0;                                            // Parameter range at which the population has converged (PEPS)

    // Structure of the population and its evolution
    int numComplexes = 0;                                                   // Number of complexes in the initial population (NGS)
    int pointsPerComplex = 0;                                               // Number of points in a complex (NPG)
    int pointsPerSubComplex = 0;                                            // Number of points in a sub-complex (NPS)
    int evolutionSteps = 0;                                                 // Evolution steps of each complex in a loop (NSPL)
    int minComplexes = 0;                                                   // Minimum number of complexes (MINGS)
    int useInitialPoint = 0;                                                // 1: the initial point is part of the initial population (INIFLG)
    unsigned int randomSeed = 0;                                            // Seed of the random number sequence

    // Parameters, in the order used by every point (transformed)
    std::vector<std::string> parameterNames;                                // Parameter names
    std::vector<double> lowerBounds;                                        // Lower bound of each parameter (BL)
    std::vector<double> upperBounds;                                        // Upper bound of each parameter (BU)
    std::vector<double> initialPoint;                                       // Initial parameter values (A)
};

// State of the search, carried from one loop to the next
struct SceState {
    // Counters
    int trials = 0;                                                         // Trials counted against the budget (ICALL)
    int evaluations = 0;                                                    // Points solved, including those that are not counted as trials
    int solves = 0;                                                         // Model solves made. Points found in the cache are not included.
    long long randomNumbers = 0;                                            // Random numbers used
    long long outputSize = 0;                                               // Size of sce.out, which is continued from here

    // Position in the search
    bool newPopulation = false;                                             // true: the population was just generated, and has not evolved yet
    int lastComplex = 0;                                                    // Complex at which the last loop stopped (IGS)
    int lastStep = 0;                                                       // Evolution step at which the last loop stopped (LOOP)

    // Best solution, and the best objective of the population in the last 20 loops (CRITER)
    double bestObjective = std::numeric_limits<double>::infinity();         // Objective of the best solution
    std::vector<double> bestAlternative;                                    // Best solution, empty before the initial point is solved
    std::vector<double> loopObjectives = std::vector<double>(20, std::numeric_limits<double>::infinity()); // Most recent loop last

    // Population
    int numComplexes = 0;                                                   // Number of complexes, which can be reduced as the search proceeds (NGS1)
    int pointsPerComplex = 0;                                               // Number of points in a complex (NPG)
    int missingPoints = 0;                                                  // Points at the end of the population that were never generated
    std::vector<double> standardDeviations;                                 // Standard deviation of each parameter over its range (XNSTD)
    std::vector<std::vector<double>> population;                            // Points of the population (X)
    std::vector<double> objectives;                                         // Objective of each point (XF)
};

// Contents of a checkpoint file, used to restore the search when warm starting
struct SceCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                             // Checkpoint file the search was read from
    int version = 0;                                                        // Checkpoint format version
    int loop = 0;                                                           // Shuffling loop
    SceCheckpointStatus status = SceCheckpointStatus::Pending;              // Progress of the loop

    // Setup, state and results
    SceSetup setup;                                                         // Setup used by the loop
    SceState state;                                                         // State at the start of the loop, or at its end once it is evaluated
    std::vector<SceBatch> batches;                                          // Batches solved since that state
};


class SCEUA : public Algorithm {
   public:
        // Define constructors and destructors
        SCEUA();
        ~SCEUA(void){ DBG_PRINT("SCEUA::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern(void);                     // Pattern of the checkpoint file names, for messages

        // Solution functions
        void Optimize(void);                                                // Function to optimize a solution using SCEUA
        void Calibrate(void);                                               // Function to solve least squares fitting using SCEUA
        int  GetCurrentIteration(void) { return m_CurIter; }

        // Output functions
        void WriteStartingMetrics(void);                                    // Function to write the starting SCEUA metrics
        void WriteEndingMetrics(void);                                      // Function to write the ending SCEUA metrics

   private:
        // Setup functions
        void InitFromFile(IroncladString pFileName);                        // Reads the input file and writes sce.in
        void scein(void);                                                   // Reads and checks the setup in sce.in
        void WriteSceHeader(const SceSetup& setup);                         // Writes a setup to sce.out

        // Steps of the search
        void StartAnalysis(void);                                           // Starts a new search from the initial point
        void EvaluateInitialPopulation(void);                               // Performs loop 0: the initial point and population
        bool PrepareNextLoop(void);                                         // Checks the stopping criteria. Returns false if the search has ended.
        void EvolvePopulation(void);                                        // Performs the current shuffling loop and records it
        void EvolveComplex(int igs);                                        // Evolves one complex of the population
        void GeneratePoints(int firstRow, std::vector<int> rows);           // Generates and solves random points of the population
        void FinishPopulation(void);                                        // Sorts, reports and checkpoints a population that was just generated
        void SortPopulation(void);                                          // Sorts the population and keeps its best point
        void WriteLoopSummary(void);                                        // Writes the population summary of the loop to sce.out
        void WriteSummaryHeader(void);                                      // Writes the column names of the population summary to sce.out
        void WriteSearchEnd(void);                                          // Writes the final population best to sce.out

        // Functions converted from the original FORTRAN implementation
        void cce(std::vector<std::vector<double>>& s, std::vector<double>& sf, int* icall);
        void getpnt(int idist, std::vector<double>& x, const std::vector<double>& std, const std::vector<double>& xi);
        void sort(int n, std::vector<std::vector<double>>& rb, std::vector<double>& ra);
        void sort(int n, std::vector<int>& ra);
        double parstt(int npt);
        void comp(int ngs1, int ngs2, int npg);
        void chkcst(int nopt, const double* x, const double* bl, const double* bu, int* ibound);

        // Model evaluation functions
        void ApplyParameterCorrections(std::vector<double>& x);             // Applies parameter corrections to a point and stores the corrected values back into it
        void EvaluateAlternatives(const std::vector<std::vector<double>>& alternatives,
                                  std::vector<double>& objectives);         // Solves a set of points, unless their results were restored
        double EvaluateAlternative(const std::vector<double>& x);           // Solves a single point
        void UpdateBest(const std::vector<std::vector<double>>& points,
                        const std::vector<double>& objectives);             // Updates the running best
        bool MatchesRestoredBatch(const std::vector<std::vector<double>>& points); // true if the next restored results belong to these points
        void DiscardRestoredBatches(void);                                  // Counts and discards restored results that can't be used
        bool IsInsideBounds(const std::vector<double>& x);                  // true if a point is inside the parameter bounds

        // Restore functions
        void RestoreCheckpoint(SceCheckpoint checkpoint);                   // Restores the search, reconciling changes to the setup
        void ApplySetup(const SceSetup& setup);                             // Applies a changed setup between two loops
        void MoveInsideBounds(void);                                        // Moves the restored state inside changed parameter bounds
        void AddWarmStartNote(std::string text);                            // Reports a difference and keeps it for the ending metrics
        void OpenSceOutput(const SceSetup& setup);                          // Opens sce.out, continuing a restored search where it stopped

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        std::string DescribeState(void);                                    // Formats the state of the search, for either section
        void WriteCheckpointPending(void);                                  // Writes the setup and state at the start of the loop
        void WriteCheckpointResults(const SceBatch& batch);                 // Appends the points and objectives of a batch
        void WriteCheckpointEvaluated(void);                                // Appends the state at the end of the loop
        void WriteCheckpointComplete(void);                                 // Marks the loop as the end of the analysis
        static std::optional<SceCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Reads one checkpoint file
        static std::optional<SceCheckpoint> ReadLatestCheckpoint(void);     // Reads the most recent usable checkpoint

        // Configuration variables
        int m_Budget; //MAXN
        int m_Kstop; //KSTOP
        double m_Pcento; //PCENTO
        double m_Peps; //peps
        int m_NumComplexes; //NGS
        int m_Seed; //ISEED
        int m_UserConfig; //IDEFLT
        int m_PtsPerComplex; //NPG
        int m_PtsPerSubComplex; //NPS
        int m_NumEvoSteps; //NSPL
        int m_MinComplexes; //MINGS
        int m_UseInitPt; //INIFLG
        int m_OutputMode; //IPRINT
        int m_np; //number of parameters
        double * m_pParams = NULL; //PARAMS
        double * m_pLower = NULL; //LOWER
        double * m_pUpper = NULL; //UPPER
        bool m_bUseInitPt = false;

        // Solution tracking variables
        int m_CurIter = 0;                                                  // Counter for the number of records written to the log file
        double m_PctComplete = 0.00;                                        // Percentage of the budget that has been used
        SceSetup m_Setup;                                                   // Setup in use
        SceState m_State;                                                   // Current state of the search
        int m_Loop = 0;                                                     // Current shuffling loop (NLOOP)
        std::vector<double> m_LoopBest;                                     // Best point of the population after the last loop (BESTX)
        double m_LoopBestObjective = INFINITY;                              // Objective of m_LoopBest (BESTF)
        double m_LoopWorstObjective = INFINITY;                             // Worst objective of the population after the last loop (WORSTF)
        bool m_bQuit = false;                                               // true: the user asked the search to stop
        FILE* m_pOut = NULL;                                                // The sce.out summary file
        std::string m_SetupMessages;                                        // Warnings about the setup, for sce.out

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedLoop = -1;                                             // Loop of the checkpoint the search resumed from
        SceCheckpointStatus m_ResumedStatus = SceCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish a pending loop (-1: none pending)
        int m_ResumedPoints = 0;                                            // Number of points in the pending loop
        bool m_bCheckpointComplete = false;                                 // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Warm start variables specific to the SCE algorithm
        bool m_bSeedGiven = false;                                          // true: the input file has a RandomSeed
        bool m_bCheckRecord = false;                                        // true: the resumed loop may already be in the output file
        bool m_bFirstBatch = false;                                         // true: the next batch solved is the first since the search resumed
        int m_NumBatches = 0;                                               // Number of batches since the last pending or evaluated section
        std::vector<SceBatch> m_RestoredBatches;                            // Batches that were solved before the search was interrupted
        std::optional<SceSetup> m_NextSetup;                                // Changed setup that starts once the interrupted loop is finished
}; /* end class SCEUA */

void SCEUA_Program(int argC, StringType argV[]);

#endif /* SCEUA_H */
