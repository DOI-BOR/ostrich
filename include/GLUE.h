/**************************************************************************************************************************************************************

Generalized Likelihood Uncertainty Estimation (GLUE), as described in Beven and Binley (1992). GLUE repeatedly draws batches of uniformly random parameter
sets and retains the best NumBehavioral samples. Samples with an objective below the behavioral threshold are considered behavioral. The search ends when
the desired number of behavioral samples has been found, or when the sample budget (MaxSamples) has been consumed. Each batch of samples is solved using
the MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

#ifndef GLUE_H
#define GLUE_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <stdlib.h>

// Include C++ classes
#include <filesystem>
#include <iostream>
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

The whole search is a single step, so it is checkpointed to one file, OstGlueSearch_0.txt, which grows as the search progresses:
- A pending section holds the settings and the parameters. It is written when the search starts, and again each time it is resumed.
- A samples section is written before each batch of samples is solved, and a results section after the batch is solved and recorded.
- An evaluated section and a completion marker are written once the search ends.
A warm start reads every sample from the file, then selects the retained samples again. The number of retained samples, the threshold and the parameter bounds
can therefore change between runs.
**************************************************************************************************************************************************************/

// Progress of the search held in the checkpoint file
enum class GlueCheckpointStatus {
    Pending,                                                            // Search not finished
    Evaluated,                                                          // Search finished and recorded
    Complete                                                            // Analysis finished
};

// Setup of the analysis when the checkpoint was written, compared with the input file when warm starting
struct GlueSetup {
    // Settings
    int samplesPerIteration = 0;                                        // Number of samples solved per iteration
    int numDesired = 0;                                                 // Desired number of behavioral samples
    long long maxSamples = 0;                                           // Sample budget
    double threshold = 0.0;                                             // Behavioral threshold

    // Parameters, in the order used by every sample, with their bounds
    std::vector<std::string> parameterNames;                            // Parameter names
    std::vector<double> lowerBounds;                                    // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                    // Upper bound of each parameter (transformed)
};

// Contents of the checkpoint file, used to restore the search when warm starting
struct GlueCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                         // Checkpoint file the search was read from
    int version = 0;                                                    // Checkpoint format version
    GlueCheckpointStatus status = GlueCheckpointStatus::Pending;        // Progress of the search

    // Setup of the most recent run
    GlueSetup setup;

    // State of the search
    int iterations = 0;                                                 // Number of iterations finished
    std::vector<std::vector<double>> samples;                           // Every solved sample, in the order they were generated
    std::vector<double> objectives;                                     // Objective of each solved sample
    std::vector<std::vector<double>> waiting;                           // Samples without results, which were being solved when the search stopped
    long long numGenerated = 0;                                         // Number of samples generated, including any that were never solved
};


class GLUE : public Algorithm {
    public:
        // Define constructors and destructors
        GLUE();
        ~GLUE(void) { DBG_PRINT("GLUE::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if a checkpoint file is in the working directory
        static std::string CheckpointFilePattern(void);                     // Name of the checkpoint file, for messages

        // Solution functions
        void Optimize(void);                                                // Function to approximate uncertainty using GLUE

        // Output functions
        void WriteStartingMetrics(void);                                    // Function to write the starting GLUE metrics
        void WriteEndingMetrics(void);                                      // Function to write the ending GLUE metrics

    private:
        // A retained sample
        struct Sample {
            double objective = HUGE_VAL;                                    // Objective function value
            std::vector<double> parameters;                                 // Parameter set (transformed). Empty until a sample is retained.
        };

        // Configuration variables
        int m_SamplesPerIter = 10;                                          // Number of samples generated and solved per iteration
        int m_NumDesired = 10;                                              // Desired number of behavioral samples
        long long m_MaxSamples = 100;                                       // Sample budget
        double m_Threshold = 1000.00;                                       // Behavioral threshold (behavioral samples are strictly below)

        // Solution tracking variables
        std::vector<Sample> m_Behavioral;                                   // The best m_NumDesired samples, sorted from best to worst
        int m_NumFound = 0;                                                 // Number of retained samples that are behavioral
        int m_CurIter = 0;                                                  // Number of iterations finished
        long long m_NumSamples = 0;                                         // Number of samples finished, compared with the sample budget
        std::vector<std::vector<double>> m_Samples;                         // Samples waiting to be solved. Empty if the next iteration needs new ones.

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedIteration = -1;                                        // Number of iterations finished when the search stopped
        GlueCheckpointStatus m_ResumedStatus = GlueCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish the interrupted iteration (-1: none)
        int m_ResumedSamples = 0;                                           // Number of samples in the interrupted iteration
        bool m_bCheckpointEvaluated = false;                                // true: the checkpoint holds the final result of the search
        bool m_bCheckpointComplete = false;                                 // true: the checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Solution functions
        bool IsSearchFinished(void);                                        // Function to check if enough samples have been found or solved
        void EvaluateIteration(void);                                       // Function to solve a batch of samples and record the iteration
        std::vector<double> GenerateSample(void);                           // Function to generate a uniformly random parameter set
        // Function to revise the retained samples
        void UpdateBehavioral(const std::vector<std::vector<double>>& samples, const std::vector<double>& objectives);
        void SetParameterGroup(std::vector<double> parameters);             // Function to set values into the parameter group
        bool IsInsideBounds(const std::vector<double>& sample);             // Function to check a sample against the current parameter bounds

        // Start functions
        void StartAnalysis(void);                                           // Function to start a new search
        void RestoreCheckpoint(GlueCheckpoint checkpoint);                  // Function to restore the search, reconciling changes to the setup
        void SkipRandomNumbers(long long numGenerated);                     // Function to skip the random numbers used by the previous run

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        GlueSetup DescribeSetup(void);                                      // Function to collect the setup, to write it or compare it between runs
        void WriteCheckpointPending(void);                                  // Function to append the setup of the analysis
        void WriteCheckpointSamples(void);                                  // Function to append the samples that are about to be solved
        void WriteCheckpointResults(const std::vector<double>& objectives); // Function to append the objectives of the samples
        void WriteCheckpointEvaluated(void);                                // Function to append the final result of the search
        void WriteCheckpointComplete(void);                                 // Function to mark the checkpoint as the end of the analysis
        static std::optional<GlueCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Function to read a checkpoint file
};

void GLUE_Program(int argC, StringType argV[]);

#endif /* GLUE_H */
