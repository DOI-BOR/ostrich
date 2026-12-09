/**************************************************************************************************************************************************************

A Genetic Algorithm applies concepts (namely survival of the fittest and natural selection) from evolutionary theory to optimization problems. The
Genetic Algorithm starts with a population of coded solutions and evolves this population using the processes of Crossover and  Mutation such that each
successive genration of solutions is an improvement  (on average) over previous generations.

**************************************************************************************************************************************************************/

#ifndef GENETIC_ALGORITHM_H
#define GENETIC_ALGORITHM_H

// Include C classes
#include <mpi.h>
#include <math.h>
#include <time.h>
#include <stdlib.h>

// Include C++ classes
#include <algorithm>
#include <filesystem>
#include <limits>
#include <numeric>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

// Include custom classes
#include "MyHeaderInc.h"
#include "Algorithm.h"
#include "Gene.h"
#include "QuadTree.h"
#include "StatUtility.h"
#include "LatinHypercube.h"
#include "ParameterGroup.h"
#include "ReadUtility.h"
#include <ParameterABC.h>
//#include "StatsClass.h"
#include "Exception.h"
#include "Utility.h"


/**************************************************************************************************************************************************************
Warm start checkpoint

The population is checkpointed to one file per generation, OstGaGeneration_<g>.txt. The file is created with the pending state of the generation (the members
about to be evaluated) and is appended with the evaluated state once the generation has been evaluated and recorded. A completion marker is appended to the
file of the final generation when the analysis ends. A warm start resumes from the most recent checkpoint.
**************************************************************************************************************************************************************/

// Progress of the generation held in a checkpoint file, given by the last complete section of the file
enum class GaCheckpointStatus {
    Pending,                                                                     // Members written, generation not yet fully evaluated
    Evaluated,                                                                   // Generation evaluated and recorded
    Complete                                                                     // Analysis finished after this generation
};

// State of the population read from a checkpoint file, used to restore the population when warm starting
struct GaCheckpoint {
    // Identification of the checkpoint
    std::filesystem::path file;                                                  // Checkpoint file the state was read from
    int version = 0;                                                             // Checkpoint format version
    int generation = 0;                                                          // Generation the members belong to
    GaCheckpointStatus status = GaCheckpointStatus::Pending;                     // Most recent complete section within the file

    // Settings of the analysis when the checkpoint was written, compared with the input file when warm starting
    int populationSize = 0;                                                      // Number of members
    double mutationRate = 0.0;                                                   // Mutation rate
    int survivors = 0;                                                           // Number of best members kept unchanged each generation
    double crossoverRate = 0.0;                                                  // Crossover rate
    int numGenerations = 0;                                                      // Maximum number of generations
    int initType = RANDOM_INIT;                                                  // Population initialization method
    double stopVal = 0.0;                                                        // Convergence value that stops the analysis

    // Parameters, in the order used by every member vector, with their bounds
    std::vector<std::string> parameterNames;                                     // Parameter names
    std::vector<double> lowerBounds;                                             // Lower bound of each parameter (transformed)
    std::vector<double> upperBounds;                                             // Upper bound of each parameter (transformed)

    // Population state carried between generations
    double curStop = 1000.0;                                                     // Convergence value
    double bestObjective = std::numeric_limits<double>::infinity();             // Objective of the best solution
    std::vector<double> bestAlternative;                                         // Best solution, empty before the initial population is evaluated

    // Members, one entry per member. An objective is infinite until the member is evaluated.
    std::vector<std::vector<double>> members;                                    // Parameter values of each member
    std::vector<double> objectives;                                              // Objective of each member
};


class GeneticAlgorithm : public Algorithm {
   public:
        // Define constructors and destructors
        GeneticAlgorithm();      
        ~GeneticAlgorithm(void){ DBG_PRINT("GeneticAlgorithm::DTOR"); Destroy(); }
        void Destroy(void);

        // Warm start functions
        static bool CheckpointsExist();                                          // true if checkpoint files are in the working directory
        static std::string CheckpointFilePattern();                              // Pattern of the checkpoint file names, for messages

        // Define sampling functions used by the GA algorithm
        std::vector<std::vector<double>> CreateInitialSample(int sampleSize);   // Function to create an initial sample at the start of the analysis
        void CreateSample(std::vector<double>& objectives, std::vector<double>& objectivesScratch, std::vector<std::vector<double>>& samples, 
                        std::vector<std::vector<double>>& samplesScratch);      // Function to create ongoing samples for each iteration

        // Solution functions
        void Optimize(void);                                                // Function to optimize a solution using GA
        void Calibrate(void);                                               // Function to solve least squares fitting using GA
      
        // Output functions
        void WriteStartingMetrics(void);                                      // Function to write the starting GA metrics
        void WriteEndingMetrics(void);                                        // Function to write the ending GA metrics
      

   private:
        // Configuration variables
        int m_NumGenerationsMaximum = 10;                                    // Number of solution generations 
        int m_NumSurvivors = 1;                                              // Number of best unmodified survivors per generation
        int m_NumPopulation = 50;                                            // Number of members within each generation
        double m_MutationRate = 0.05;                                        // Mutation rate within the population       
        double m_CrossoverRate = 0.90;                                       // Crossover rate within the population
        int m_InitType = RANDOM_INIT;                                        // Initializaiton strategy used to create the initial generation 
        double m_StopVal = 0.0001;                                           // Convergence tolerance used to stop the analysis
        RealEncodedGene* m_pGenes;                                           // Genes that represent the parameters

        // Solution tracking variables
        int m_Generation = 0;                                                // Counter for the current generation number
        double m_CurStop = 1000.0;                                           // Current convergence value to be compared against m_StopVal
        
        double m_BestObjectiveIteration = INFINITY;                          // Best objective within the iteration
        int m_BestObjectiveIndexIteration = -1;                              // Best objective index within the iteration

        // Population state - one entry per member
        std::vector<std::vector<double>> m_Population;                       // Parameter values of each member of the current generation
        std::vector<double> m_Objectives;                                    // Objective of each member, infinite until the member is evaluated

        // Warm start tracking variables
        bool m_bResumed = false;                                             // true: the analysis resumed from a checkpoint
        int m_ResumedGeneration = -1;                                        // Generation of the checkpoint the analysis resumed from
        GaCheckpointStatus m_ResumedStatus = GaCheckpointStatus::Pending;    // Status of the checkpoint the analysis resumed from
        int m_ResumedFirstUnsolved = -1;                                     // First member of the resumed generation still to solve (-1: none)
        int m_ResumedSolves = -1;                                            // Model solves needed to finish the resumed generation (-1: none needed)
        bool m_bCheckpointComplete = false;                                  // true: the latest checkpoint has been marked complete
        std::vector<std::string> m_WarmStartNotes;                           // Differences between the checkpoint and the current setup

        // Solution functions
        void GetBestObjective(std::vector<double> objectives);              // Function to get the best objective from the population
        double CalcMeanFitness(std::vector<double> objectives);             // Function to calculate the mean fitness of the population
        double CalcMedianFitness(std::vector<double> objectives);           // Function to calcualte the median fitness of the population

        void Crossover(std::vector<double>& objectives, std::vector<double>& objectivesScratch, std::vector<std::vector<double>>& samples,
                      std::vector<std::vector<double>>& samplesScratch);    // Function to crossover the population to generate a new population
        void Mutate(std::vector<std::vector<double>>& scratch);             // Function to mutate the population to generate a new population
        void CreateNextGeneration();                                        // Function to replace the population with the next generation
        void EvaluateGeneration(int generation, int firstUnsolved, bool writeRecord); // Function to evaluate the population, revise the best, and record it

        // Start functions
        void StartAnalysis();                                                // Starts a new analysis with the initial population
        void RestoreCheckpoint(GaCheckpoint checkpoint);                     // Restores the population from a checkpoint, reconciling changes to the setup

        // Checkpoint functions. File names, formatting and parsing use the shared functions in Utility, WriteUtility2 and ReadUtility.
        void WriteCheckpointPending(int generation);                         // Creates the checkpoint file of a generation with its pending state
        void WriteCheckpointEvaluated(int generation);                       // Appends the evaluated state of a generation to its checkpoint file
        void WriteCheckpointComplete(int generation);                        // Marks the checkpoint file of a generation as the end of the analysis
        static std::optional<GaCheckpoint> ReadCheckpointFile(const std::filesystem::path& file); // Reads one checkpoint file
        static std::optional<GaCheckpoint> ReadLatestCheckpoint();           // Reads the most recent usable checkpoint file

};

void GA_Program(int argC, StringType argV[]);

#endif 


