/**************************************************************************************************************************************************************

Balanced Exploration-Exploitation Random Search (BEERS) applies a balanced approach to randomly search a parameter space. The search initially favors
exploration of the search space and will try to maximize the distance between points that are evaluated. As the search progresses the algorithm favors
exploitation and will favor points that are close to the current optimal. To facilitate exploration vs. exploitation the algorithm maintains an archive of
every point that is ever evaluated during the search.

Each candidate depends on the objective of every previously evaluated candidate, so the samples are evaluated one at a time using the shared MPI
work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

#ifndef BEERS_H
#define BEERS_H

// Include C classes
#include <mpi.h>
#include <math.h>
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
#include "ReadUtility.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The whole search is a single step, so it is checkpointed to one file, OstBeersSearch_0.txt, which grows as the search progresses:
- A pending section holds the settings and the parameters. It is written when the search starts, and again each time it is resumed.
- A sample section is written before each sample is solved, and a results section after the sample is solved and recorded.
- An evaluated section and a completion marker are written once the search ends.
A warm start reads every sample from the file and builds the archive again.
**************************************************************************************************************************************************************/

// Progress of the search held in the checkpoint file
enum class BeersCheckpointStatus {
    Pending,                                                                // Search not finished
    Evaluated,                                                              // Search finished and recorded
    Complete                                                                // Analysis finished
};

// Setup of the analysis when the checkpoint was written, compared with the input file when warm starting
struct BeersSetup {
    int numSamples = 0;                                                     // Number of samples to evaluate

    // Parameters, in the order used by every sample, with their bounds
    std::vector<std::string> parameterNames;                                // Parameter names
    std::vector<double> lowerBounds;                                        // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                        // Upper bound of each parameter (transformed)
};

// Contents of the checkpoint file, used to restore the search when warm starting
struct BeersCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                             // Checkpoint file the search was read from
    int version = 0;                                                        // Checkpoint format version
    BeersCheckpointStatus status = BeersCheckpointStatus::Pending;          // Progress of the search

    // Setup of the most recent run
    BeersSetup setup;

    // State of the search
    std::vector<std::vector<double>> samples;                               // Every solved sample, in the order they were generated
    std::vector<double> objectives;                                         // Objective of each solved sample
    std::vector<double> waiting;                                            // Sample that was being solved when the search stopped, or empty
    long long randomNumbers = 0;                                            // Random numbers used to generate the samples
};


class BEERS : public Algorithm {
   public:
        // Define constructors and destructors
        BEERS();
        ~BEERS(void){ DBG_PRINT("BEERS::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if a checkpoint file is in the working directory
        static std::string CheckpointFilePattern(void);                     // Name of the checkpoint file, for messages

        // Solution functions
        void Optimize(void);                                                // Function to perform the BEERS search
        void Calibrate(void);                                               // Function to perform the BEERS search in LS fitting mode

        // Output functions
        void WriteStartingMetrics(void);                                     // Function to write the starting BEERS metrics
        void WriteEndingMetrics(void);                                       // Function to write the ending BEERS metrics

   private:
        // Archive member
        struct ArchiveMember {
            std::vector<double> X;                                          // Parameters (transformed)
            double F = INFINITY;                                            // Objective
            double Z = 0;                                                   // Rank: number of archive members that are better or equal
            double P = 0;                                                   // Model probability
        };

        // Configuration variables
        int m_NumSamples = 25;                                              // Number of samples to evaluate (computational budget)

        // Search space information
        std::vector<double> m_Min;                                          // Lower bound (transformed) for each parameter
        std::vector<double> m_Range;                                        // Range (transformed) for each parameter
        double m_MaxDist = 1.00;                                            // Maximum normalized distance in the search space
        double m_MinProbAccept = 0.00;                                      // Minimum acceptance probability, increased to guarantee acceptance

        // Solution tracking variables
        std::vector<ArchiveMember> m_Archive;                               // Evaluated samples inside the bounds, in evaluation order
        int m_CurSample = 0;                                                // Number of samples evaluated
        std::vector<double> m_Sample;                                       // Sample waiting to be solved. Empty if a new one is needed.
        long long m_NumRandoms = 0;                                         // Random numbers used to generate the samples

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedSample = 0;                                            // Number of samples evaluated when the search stopped
        BeersCheckpointStatus m_ResumedStatus = BeersCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish the interrupted sample (-1: none)
        bool m_bCheckpointEvaluated = false;                                // true: the checkpoint holds the final result of the search
        bool m_bCheckpointComplete = false;                                 // true: the checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Solution functions
        bool IsSearchFinished(void);                                        // Checks if enough samples have been evaluated
        void EvaluateSample(void);                                          // Generates and evaluates a sample, and records the result
        double NextRandom(void);                                            // Returns a random number from 0 to 1, and counts it
        std::vector<double> GenerateSample(void);                           // Generates a random sample inside the bounds
        std::vector<double> SelectCandidate(void);                          // Generates random samples until one is accepted
        bool AddToArchive(const std::vector<double>& sample, double objective); // Adds a sample. Returns true if it is the best so far.
        double Evaluate(std::vector<double> parameters);                    // Evaluates a single sample
        std::vector<double> ApplyParameterGroup(std::vector<double> parameters); // Sets values into the parameter group and reads them back (integer snapping)
        void SetParameterGroup(std::vector<double> parameters);             // Sets values into the parameter group
        void AssignModelProbs(double Fbest);                                // Computes the likelihood of each archive member
        void CalcProbabilities(const std::vector<double>& candidate, double& Pexploit, double& Pexplore);
        void AdjustRanks(int currentIndex);                                 // Adjusts the archive ranks for the newest member
        void WriteArchive(void);                                            // Writes the archive to OstArchive.txt
        bool IsInsideBounds(const std::vector<double>& sample);             // Checks a sample against the current parameter bounds

        // Start functions
        void StartAnalysis(void);                                           // Starts a new search
        void RestoreCheckpoint(BeersCheckpoint checkpoint);                 // Restores the search, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        BeersSetup DescribeSetup(void);                                     // Collects the setup, to write it or compare it between runs
        void WriteCheckpointPending(void);                                  // Appends the setup of the analysis
        void WriteCheckpointSample(void);                                   // Appends the sample that is about to be solved
        void WriteCheckpointResults(double objective);                      // Appends the objective of the sample
        void WriteCheckpointEvaluated(void);                                // Appends the final result of the search
        void WriteCheckpointComplete(void);                                 // Marks the checkpoint as the end of the analysis
        static std::optional<BeersCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Reads a checkpoint file
};

void BEERS_Program(int argC, StringType argV[]);

#endif /* BEERS_H */
