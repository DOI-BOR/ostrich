/**************************************************************************************************************************************************************

An implementation of a sampling algorithm, loosely based on Big Bang-Big Crunch (BB-BC). An initial set of Latin Hypercube samples is evaluated, and each
subsequent iteration samples the space around the current best solution using a search radius that shrinks as the analysis progresses. The samples of each
iteration are solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

#ifndef SAMPLING_ALGORITHM_H
#define SAMPLING_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <stdlib.h>

// Include C++ classes
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <limits>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "LatinHypercube.h"
#include "ParameterGroup.h"
#include "ReadUtility.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The search is checkpointed to one file per iteration, OstSmpIteration_<i>.txt. The file is created with the pending state of the iteration (the samples about to
be solved) and is appended with the evaluated state once the iteration has been solved and recorded. A completion marker is appended to the file of the final
iteration when the analysis ends. A warm start resumes from the most recent checkpoint.
**************************************************************************************************************************************************************/

// Progress of the iteration held in a checkpoint file, given by the last complete section of the file
enum class SmpCheckpointStatus {
    Pending,                                                                // Samples written, iteration not yet fully solved
    Evaluated,                                                              // Iteration solved and recorded
    Complete                                                                // Analysis finished after this iteration
};

// Setup of the analysis when the checkpoint was written, compared with the input file when warm starting
struct SmpSetup {
    // Evaluation budget and the schedule in use
    int maxEvaluations = 0;                                                 // Targeted maximum number of model evaluations
    int maxIterations = 0;                                                  // Number of iterations
    int numSamples = 0;                                                     // Number of samples per iteration
    int numExtra = 0;                                                       // Number of extra initial samples

    // Parameters, in the order used by every sample, with their bounds
    std::vector<std::string> parameterNames;                                // Parameter names
    std::vector<double> lowerBounds;                                        // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                        // Upper bound of each parameter (transformed)
};

// State of the search carried from one iteration to the next
struct SmpState {
    int evaluations = 0;                                                    // Number of samples finished
    long long randomNumbers = 0;                                            // Random numbers used to create samples
    double bestObjective = std::numeric_limits<double>::infinity();         // Objective of the best solution
    std::vector<double> bestAlternative;                                    // Best solution, empty before the initial samples are solved
    std::vector<double> standardDeviations;                                 // Standard deviation of each parameter
    std::vector<double> forwardWeights;                                     // Forward perturbation weight of each parameter
};

// Contents of a checkpoint file, used to restore the search when warm starting
struct SmpCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                             // Checkpoint file the search was read from
    int version = 0;                                                        // Checkpoint format version
    int iteration = 0;                                                      // Iteration the samples belong to
    SmpCheckpointStatus status = SmpCheckpointStatus::Pending;              // Most recent complete section within the file

    // Setup, state and samples
    SmpSetup setup;                                                         // Setup of the analysis
    SmpState state;                                                         // State after the most recent complete section
    std::vector<std::vector<double>> samples;                               // Samples of the iteration
};


class SamplingAlgorithm : public Algorithm {
   public:
        // Define constructors and destructors
        SamplingAlgorithm();
        ~SamplingAlgorithm(void){ DBG_PRINT("SamplingAlgorithm::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern(void);                     // Pattern of the checkpoint file names, for messages

        // Define sampling functions used by the sampling algorithm
        std::vector<std::vector<double>> CreateInitialSample(int sampleSize);    // Function to create the initial Latin Hypercube sample
        std::vector<std::vector<double>> CreateSample(int sampleSize);           // Function to create a sample around the current best solution

        // Solution functions
        void Optimize(void);                                                // Function to optimize a solution using the sampling algorithm

        // Output functions
        void WriteStartingMetrics(void);                                     // Function to write the starting sampling metrics
        void WriteEndingMetrics(void);                                       // Function to write the ending sampling metrics

   private:
        // Configuration variables
        int m_MaxEvals = 100;                                               // Targeted maximum number of model evaluations
        double m_Radius = 4.00;                                             // Search radius, in units of the parameter standard deviations

        // Sampling schedule, derived from m_MaxEvals
        int m_MaxIter = 10;                                                 // Maximum number of iterations [sqrt(m_MaxEvals)]
        int m_NumSamples = 10;                                              // Number of samples per iteration [m_MaxEvals / m_MaxIter]
        int m_NumExtra = 0;                                                 // Number of extra initial samples [m_MaxEvals - (m_MaxIter * m_NumSamples)]

        // Sampling state - one entry per parameter
        std::vector<double> m_Lwr;                                          // Lower bound (transformed) for each parameter
        std::vector<double> m_Upr;                                          // Upper bound (transformed) for each parameter
        std::vector<double> m_SD;                                           // Parameter standard deviations
        std::vector<double> m_Fwd;                                          // Forward perturbation weights (probability that dX is positive)

        // Solution tracking variables
        int m_CurIter = 0;                                                  // Counter for the current iteration number
        int m_AlgCount = 0;                                                 // Number of samples generated by the algorithm and solved
        long long m_NumRandoms = 0;                                         // Random numbers used by CreateSample()
        std::vector<std::vector<double>> m_Samples;                         // Samples waiting to be solved. Empty if the next iteration needs new ones.

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedIteration = -1;                                        // Iteration of the checkpoint the search resumed from
        SmpCheckpointStatus m_ResumedStatus = SmpCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves needed to finish a pending iteration (-1: none pending)
        int m_ResumedSamples = 0;                                           // Number of samples in the pending iteration
        bool m_bCheckpointComplete = false;                                 // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Solution functions
        void UpdateBest(std::vector<std::vector<double>> samples, std::vector<double> objectives); // Updates the best solution, standard deviations and weights
        void EvaluateIteration(bool writeRecord);                           // Function to solve the waiting samples and record the iteration
        void SetParameterGroup(const std::vector<double>& parameters);      // Function to set values into the parameter group

        // Start functions
        void StartAnalysis(void);                                           // Function to start a new search with the initial samples
        void RestoreCheckpoint(SmpCheckpoint checkpoint);                   // Function to restore the search, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        std::string DescribeState(void);                                    // Function to format the state of the search, for either section
        void WriteCheckpointPending(void);                                  // Function to write the setup, state and samples of the current iteration
        void WriteCheckpointEvaluated(int iteration);                       // Function to append the state after an iteration
        void WriteCheckpointComplete(int iteration);                        // Function to mark an iteration as the end of the analysis
        static std::optional<SmpCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Function to read one checkpoint file
        static std::optional<SmpCheckpoint> ReadLatestCheckpoint(void);     // Function to read the most recent usable checkpoint
};

void SMP_Program(int argC, StringType argV[]);

#endif
