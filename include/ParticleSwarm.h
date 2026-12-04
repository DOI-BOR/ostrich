/**************************************************************************************************************************************************************

Particle Swarm Optimization (PSO) applies concepts of social behavior to solve optimization problems. The PSO algorithm starts with a 'swarm' of particles
(solutions) and "flies" this population through the design space in search of the optimal solution. At each iteration, a given particle uses it's own prior
best solution (cognitive behavior) along with the current best solution of all particles (social behavior) to decide where to go next.

**************************************************************************************************************************************************************/

#ifndef PARTICLE_SWARM_H
#define PARTICLE_SWARM_H

// Include the MPI library
#include <mpi.h>

// Include C++ classes
#include <algorithm>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>
#include <iostream>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "QuadTree.h"
#include "StatUtility.h"
#include "LatinHypercube.h"
#include "ParameterGroup.h"
#include "ParameterABC.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The swarm is checkpointed to one file per generation, OstPsoGeneration_<g>.txt. The file is created with the pending state of the generation (the positions
about to be evaluated) and is appended with the evaluated state once the generation has been evaluated and recorded. A completion marker is appended to the
file of the final generation when the analysis ends. A warm start resumes from the most recent checkpoint.
**************************************************************************************************************************************************************/

// Progress of the generation held in a checkpoint file, given by the last complete section of the file
enum class PsoCheckpointStatus {
    Pending,                                                                     // Positions written, generation not yet fully evaluated
    Evaluated,                                                                   // Generation evaluated and recorded
    Complete                                                                     // Analysis finished after this generation
};

// State of the swarm read from a checkpoint file, used to restore the swarm when warm starting
struct PsoCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                                  // Checkpoint file the state was read from
    int version = 0;                                                             // Checkpoint format version
    int generation = 0;                                                          // Generation the positions belong to
    PsoCheckpointStatus status = PsoCheckpointStatus::Pending;               // Most recent complete section within the file

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    int swarmSize = 0;                                                           // Number of particles
    int numGenerations = 0;                                                      // Maximum number of generations
    double constriction = 0.0;                                                   // Constriction factor
    double cognitive = 0.0;                                                      // Cognitive weight
    double social = 0.0;                                                         // Social weight
    double inertiaInitial = 0.0;                                                 // Starting inertia weight
    double inertiaReductionRate = 0.0;                                           // Inertia reduction rate, when not linear
    bool linearInertiaReduction = false;                                         // true: inertia weight reduced linearly to zero
    int initType = RANDOM_INIT;                                                  // Population initialization method
    double stopVal = 0.0;                                                        // Convergence value that stops the analysis

    // Parameters, in the order used by every particle vector, with their bounds
    std::vector<std::string> parameterNames;                                     // Parameter names
    std::vector<double> lowerBounds;                                             // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                             // Upper bound of each parameter (transformed)

    // Swarm state carried between generations
    double inertia = 0.0;                                                        // Inertia weight used by the next swarm update
    int numUpperViolations = 0;                                                  // Upper bound violations so far
    int numLowerViolations = 0;                                                  // Lower bound violations so far
    double curStop = 1000.0;                                                     // Convergence value
    double bestObjective = std::numeric_limits<double>::infinity();             // Objective of the global best
    std::vector<double> bestAlternative;                                         // Global best position, empty before the initial swarm is evaluated

    // Particles, one entry per particle
    std::vector<std::vector<double>> positions;                                  // Positions of the generation
    std::vector<std::vector<double>> velocities;                                 // Velocities that produced the positions
    std::vector<std::vector<double>> personalBestPositions;                      // Personal best positions, empty before the initial swarm is evaluated
    std::vector<double> personalBestObjectives;                                  // Personal best objectives, empty before the initial swarm is evaluated
};


class ParticleSwarm : public Algorithm {
   public:
        // Define constructors and destructors
        ParticleSwarm();
        ~ParticleSwarm() { DBG_PRINT("ParticleSwarm::DTOR"); Destroy(); }
        void Destroy();

        // Warm start functions
        static bool CheckpointsExist();                                          // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern();                              // Pattern of the checkpoint file names, for messages
        bool RestoreCompletedAnalysis();                                         // Loads the best solution if warm starting from a completed analysis (PSO-GML hybrid)

        // Define sampling functions used by the PSO algorithm
        std::vector<std::vector<double>> CreateInitialSwarm(int swarmSize);      // Function to create an initial swarm at the start of the analysis
        void UpdateSwarm(int generation);                                        // Function to update particle velocities/positions for the next iteration

        // Solution functions
        void Optimize();                                                    // Function to optimize a solution using PSO
        void Calibrate();                                                   // Function to solve least squares fitting using PSO

        // Output functions
        void WriteStartingMetrics();                                          // Function to write the starting PSO metrics
        void WriteEndingMetrics();                                            // Function to write the ending PSO metrics


   private:
        // Configuration variables
        int m_SwarmSize = 20;                                                // Number of particles within the swarm
        int m_NumGenerationsMaximum = 50;                                    // Number of solution generations
        double m_Constriction = 1.00;                                        // Constriction factor
        double m_Cognitive = 2.00;                                           // Cognitive weight (c1)
        double m_Social = 2.00;                                              // Social weight (c2)
        double m_Inertia = 1.20;                                             // Inertia weight
        double m_InertiaInitial = 1.20;                                      // Starting inertia weight, retained so it can be restored/reduced each generation
        double m_InertiaReductionRate = 0.10;                                // Rate at which the inertia weight is reduced each generation
        bool m_bLinearInertiaReduction = false;                              // true: linearly reduce inertia weight to zero over the course of the run
        int m_InitType = RANDOM_INIT;                                        // Initializaiton strategy used to create the initial swarm
        double m_StopVal = 0.001;                                            // Convergence tolerance used to stop the analysis

        // Solution tracking variables
        int m_Generation = 0;                                                // Counter for the current generation number
        double m_CurStop = 1000.0;                                           // Current convergence value to be compared against m_StopVal

        double m_BestObjectiveIteration = std::numeric_limits<double>::infinity(); // Best objective within the iteration
        int m_BestObjectiveIndexIteration = -1;                              // Best objective index within the iteration

        int m_NumUprViols = 0;                                               // Counter for upper bound violations (used in reporting)
        int m_NumLwrViols = 0;                                               // Counter for lower bound violations (used in reporting)

        // Quad-tree initialization support
        std::unique_ptr<QuadTree[]> m_pTrees;                                // One tree per parameter, created when first needed
        int m_TreeSize = 0;

        // Swarm state - one entry per particle
        std::vector<std::vector<double>> m_Positions;                        // Current position of each particle
        std::vector<std::vector<double>> m_Velocities;                       // Current velocity of each particle
        std::vector<std::vector<double>> m_PersonalBestPositions;            // Personal (local) best position of each particle
        std::vector<double> m_PersonalBestObjectives;                        // Personal (local) best objective of each particle

        // Warm start tracking variables
        bool m_bResumed = false;                                             // true: the analysis resumed from a checkpoint
        int m_ResumedGeneration = -1;                                        // Generation of the checkpoint the analysis resumed from
        PsoCheckpointStatus m_ResumedStatus = PsoCheckpointStatus::Pending;  // Status of the checkpoint the analysis resumed from
        int m_ResumedSolves = -1;                                            // Model solves needed to finish a pending generation (-1: none pending)
        bool m_bCheckpointComplete = false;                                  // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                           // Differences between the checkpoint and the current setup

        // Solution functions
        double CalcSwarmMedian(std::vector<double> objectives);              // Function to calculate the median objective of the swarm
        void ConstrainToBounds(int particleIndex);                           // Function to constrain a particle to stay within parameter bounds, preserving direction of movement
        void EvaluateGeneration(int generation, bool writeRecord);           // Function to evaluate the swarm positions, revise the bests, and record the generation

        // Start functions
        void StartAnalysis();                                                // Starts a new analysis with the initial swarm
        void RestoreCheckpoint(PsoCheckpoint checkpoint);                    // Restores the swarm from a checkpoint, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        void WriteCheckpointPending(int generation);                         // Creates the checkpoint file of a generation with its pending state
        void WriteCheckpointEvaluated(int generation);                       // Appends the evaluated state of a generation to its checkpoint file
        void WriteCheckpointComplete(int generation);                        // Marks the checkpoint file of a generation as the end of the analysis
        static std::optional<PsoCheckpoint> ReadCheckpointFile(const std::filesystem::path& file); // Reads one checkpoint file
        static std::optional<PsoCheckpoint> ReadLatestCheckpoint();          // Reads the most recent usable checkpoint file


};

void PSO_Program(int argC, StringType argV[]);
void PSO_LEVMAR_Program(int argC, StringType argV[]);

#endif 
