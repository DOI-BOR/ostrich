/**************************************************************************************************************************************************************

This algorithm will "grid" the objective function surface by evaluating an exhaustive (or nearly exhaustive) set of parameter configurations. Parameter
sets are generated deterministically across a user-specified (or default) number of grid points per parameter, and are dispatched for evaluation in
batches ("mini-grids") that are solved using the shared, asynchronous MPI work-farming functionality provided by the Algorithm base class.

**************************************************************************************************************************************************************/

#ifndef GRID_ALGORITHM_H
#define GRID_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <stdlib.h>

// Include C++ classes
#include <algorithm>
#include <filesystem>
#include <limits>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "StatUtility.h"
#include "ParameterGroup.h"
#include "ReadUtility.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The whole grid is a single step, so it is checkpointed to one file, OstGridSearch_0.txt, which grows as the search progresses:
- A pending section holds the settings, the parameters and the progress of the search. It is written when the search starts, and again each time it is resumed.
- A results section holds the progress of the search after an iteration. It is written once the iteration has been solved and recorded.
- An evaluated section and a completion marker are written once every grid point has been solved.
Grid points always have the same order, so the number of finished points is enough to continue the search. The points themselves are not written.
**************************************************************************************************************************************************************/

// Progress of the search held in the checkpoint file
enum class GridCheckpointStatus {
    Pending,                                                            // Grid points remain to be solved
    Evaluated,                                                          // Every grid point solved and recorded
    Complete                                                            // Analysis finished
};

// Progress of the search, which is carried from one iteration to the next
struct GridProgress {
    int iterations = 0;                                                 // Number of iterations finished
    long long points = 0;                                               // Number of grid points finished, which is also the index of the next point
    double bestObjective = std::numeric_limits<double>::infinity();     // Objective of the best solution
    std::vector<double> bestAlternative;                                // Best solution, empty before the first iteration is finished
};

// Contents of the checkpoint file, used to restore the search when warm starting
struct GridCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                         // Checkpoint file the search was read from
    int version = 0;                                                    // Checkpoint format version
    GridCheckpointStatus status = GridCheckpointStatus::Pending;        // Most recent complete section within the file

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    std::vector<int> dimensions;                                        // Number of grid points along each parameter
    long long evalsPerIteration = 0;                                    // Number of grid points solved per iteration

    // Parameters, in the order of the grid dimensions, with their bounds
    std::vector<std::string> parameterNames;                            // Parameter names
    std::vector<double> lowerBounds;                                    // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                    // Upper bound of each parameter (transformed)

    // Progress after the last finished iteration
    GridProgress progress;
};


class GridAlgorithm : public Algorithm {
   public:
        // Define constructors and destructors
        GridAlgorithm();
        ~GridAlgorithm(void){ DBG_PRINT("GridAlgorithm::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist(void);                                 // true if a checkpoint file is in the working directory
        static std::string CheckpointFilePattern(void);                     // Name of the checkpoint file, for messages

        // Solution functions
        void Optimize(void);                                                // Function to perform the exhaustive grid search

        // Output functions
        void WriteStartingMetrics(void);                                     // Function to write the starting Grid metrics
        void WriteEndingMetrics(void);                                       // Function to write the ending Grid metrics

   private:
        // Configuration variables
        std::vector<int> m_GridDims;                                        // Number of grid points along each parameter dimension
        long long m_MiniSize = 0;                                           // Number of grid points evaluated per batch/iteration (0 == use default)

        // Grid geometry, derived from the parameter bounds and m_GridDims
        std::vector<double> m_Lwr;                                          // Lower bound (transformed) for each parameter
        std::vector<double> m_Upr;                                          // Upper bound (transformed) for each parameter
        std::vector<double> m_StepSize;                                     // Grid step size (transformed) for each parameter
        std::vector<long long> m_Rval;                                      // Rollover counts used to map a flat grid index to per-parameter indices
        long long m_GridSize = 0;                                           // Total number of points in the exhaustive grid

        // Solution tracking variables
        int m_NumIters = 0;                                                 // Total number of batches/iterations required to cover the grid
        int m_CurIter = 0;                                                  // Number of batches/iterations finished
        long long m_NumPoints = 0;                                          // Number of grid points finished, which is also the index of the next point

        // Warm start tracking variables
        bool m_bResumed = false;                                            // true: the search resumed from a checkpoint
        int m_ResumedIteration = -1;                                        // Number of iterations finished when the search stopped
        GridCheckpointStatus m_ResumedStatus = GridCheckpointStatus::Pending; // Status of the checkpoint the search resumed from
        int m_ResumedSolves = -1;                                           // Model solves made by the first iteration after resuming (-1: none)
        long long m_ResumedPoints = 0;                                      // Grid points in the first iteration after resuming
        bool m_bCheckpointEvaluated = false;                                // true: the checkpoint holds the final result of the search
        bool m_bCheckpointComplete = false;                                 // true: the checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                          // Differences between the checkpoint and the current setup

        // Warm start variables specific to the grid search
        bool m_bCheckRecord = false;                                        // true: the next iteration may already be in the output file

        // Solution functions
        double GetGridVal(long long gridIndex, int paramIndex);             // Computes the value of a parameter at a given flat grid index
        std::vector<std::vector<double>> CreateSamples(void);               // Function to create the grid points of the next iteration
        void EvaluateIteration(void);                                       // Function to solve the next grid points, revise the best and record the iteration
        void SetNumberOfIterations(void);                                   // Function to count the iterations needed to finish the grid
        void SetParameterGroup(const std::vector<double>& parameters);      // Function to set values into the parameter group

        // Start functions
        void StartAnalysis(void);                                           // Function to start a new search
        void RestoreCheckpoint(GridCheckpoint checkpoint);                  // Function to restore the search, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        std::string DescribeProgress(void);                                 // Function to format the progress of the search, for any section
        void WriteCheckpointPending(void);                                  // Function to append the settings and the progress of the search
        void WriteCheckpointResults(void);                                  // Function to append the progress after an iteration
        void WriteCheckpointEvaluated(void);                                // Function to append the final result of the search
        void WriteCheckpointComplete(void);                                 // Function to mark the checkpoint as the end of the analysis
        static std::optional<GridCheckpoint> ReadCheckpointFile(const std::filesystem::path& path); // Function to read a checkpoint file

};

void GRID_Program(int argC, StringType argV[]);

#endif
