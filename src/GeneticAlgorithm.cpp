/**************************************************************************************************************************************************************

A Genetic Algorithm applies concepts (namely survival of the fittest and natural selection) from evolutionary theory to optimization problems. The 
Genetic Algorithm starts with a population of coded solutions and evolves this population using the processes of Crossover and  Mutation such that each 
successive genration of solutions is an improvement  (on average) over previous generations.

**************************************************************************************************************************************************************/

// Include the class header
#include "GeneticAlgorithm.h"

// Include custom classes
#include "ReadUtility.h"                                                         // ConfigFile, for reading the BeginGeneticAlg block of the input file
#include "WriteUtility2.h"                                                       // FormatRoundTrip, for writing checkpoints

// Include C++ classes
#include <cmath>                                                                 // std::isfinite
#include <format>                                                                // std::format, for writing checkpoints and messages
#include <fstream>                                                               // std::ifstream and std::ofstream, for checkpoint files
#include <functional>                                                            // std::ranges::greater and std::ranges::less
#include <ranges>                                                                // std::ranges algorithms
#include <span>                                                                  // std::span, for the values on a checkpoint line
#include <string_view>                                                           // std::string_view, for the checkpoint constants
#include <utility>                                                               // std::pair, for the numbered checkpoint files


/**************************************************************************************************************************************************************
Checkpoint constants

The population is checkpointed to one file per generation, OstGaGeneration_<g>.txt. Values are written in their shortest round-trip form (FormatRoundTrip) so
that a restored population is identical to the population that was checkpointed. The shared reading, writing and file handling functions are in ReadUtility,
WriteUtility2 and Utility.
**************************************************************************************************************************************************************/
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();          // Objective of a member that has not been solved
constexpr int kCheckpointVersion = 1;                                          // Version of the checkpoint file format, checked when reading
constexpr std::string_view kCheckpointStem = "OstGaGeneration_";               // Stem of the checkpoint file names
constexpr std::string_view kCheckpointExtension = ".txt";                      // Extension of the checkpoint file names
constexpr std::string_view kCheckpointHeader = "OstrichGaCheckpoint";          // First keyword of every checkpoint file

// Path of the checkpoint file of a generation
std::filesystem::path CheckpointPath(int generation) {
    return NumberedFilePath(kCheckpointStem, generation, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
CheckpointStatusName()

Returns the name of a checkpoint status, as reported to the user.
**************************************************************************************************************************************************************/
std::string_view CheckpointStatusName(GaCheckpointStatus status) {
    switch (status) {
        case GaCheckpointStatus::Pending: return "pending";
        case GaCheckpointStatus::Evaluated: return "evaluated";
        default: return "complete";
    }
}

/**************************************************************************************************************************************************************
LeadingSolvedCount()

Returns the number of members at the start of the population whose objective is known. Members after the first unknown objective are solved when the
generation is evaluated.
**************************************************************************************************************************************************************/
int LeadingSolvedCount(const std::vector<double>& objectives) {
    const auto firstUnsolved = std::ranges::find_if(objectives, [](double objective) { return !std::isfinite(objective); });
    return static_cast<int>(std::ranges::distance(objectives.begin(), firstUnsolved));
}

} // namespace

/**************************************************************************************************************************************************************
CTOR

Initializes the population. First, all parameters are assigned default values and then the user input file is checked for overriding values.
**************************************************************************************************************************************************************/
GeneticAlgorithm::GeneticAlgorithm() {

    // Read the input file into memory
    ConfigFile config(GetInFileName(), "GeneticAlgorithm::CTOR");

    // Read the genetic algorithm settings, if the input file has a BeginGeneticAlg block
    if (config.Check("BeginGeneticAlg")) {
        // Check that the block is closed, then return to its start
        config.Find("EndGeneticAlg");
        config.Rewind();
        config.Find("BeginGeneticAlg");

        // Read each line of the block. A setting that cannot be read keeps its default value.
        for (std::string line = config.Next(); !Contains(line, "EndGeneticAlg"); line = config.Next()) {

            if (Contains(line, "PopulationSize")) {
                // Set the population size
                ReadFieldValue(line, 1, m_NumPopulation);
            }
            else if (Contains(line, "MutationRate")) {
                // Set the mutation rate
                ReadFieldValue(line, 1, m_MutationRate);
            }
            else if (Contains(line, "Survivors")) {
                // Set the number of survivors
                ReadFieldValue(line, 1, m_NumSurvivors);

                // Force the number of survivors to be at least one for the best alternative to continue to propagate.
                if (m_NumSurvivors < 1) {
                    m_NumSurvivors = 1;
                }
            }
            else if (Contains(line, "CrossoverRate")) {
                // Set the crossover rate
                ReadFieldValue(line, 1, m_CrossoverRate);
            }
            else if (Contains(line, "NumGenerations")) {
                // Set the number of generations
                ReadFieldValue(line, 1, m_NumGenerationsMaximum);
            }
            else if (Contains(line, "InitPopulationMethod")) {
                // Set the initialization method. An unknown name keeps the default method.
                if (const std::optional<int> initType = PopInitTypeFromName(ToLower(Field(line, 1)))) { m_InitType = *initType; }
            }
            else if (Contains(line, "ConvergenceVal")) {
                // Set the convergence value
                ReadFieldValue(line, 1, m_StopVal);
            }
        }
    }
    else {
        // The genetic algorithm has been specified but there is no input block. Log an error.
        LogError(ERR_FILE_IO, "Using default algorithm setup.");
    }

    //Perform setup checks of the configuration file 
    // Check that the population size is greater than zero
    if (m_NumPopulation <= 0) {
        LogError(ERR_FILE_IO, "Invalid population size");
        ExitProgram(1);
    }
    
    // Check that the mutation rate is valid
    if ((m_MutationRate < 0.00) || (m_MutationRate > 1.00)) {
        LogError(ERR_FILE_IO, "Invalid mutation rate");
        ExitProgram(1);
    }

    // Check that the crossover rate is valid
    if ((m_CrossoverRate < 0.00) || (m_CrossoverRate > 1.00)) {
        LogError(ERR_FILE_IO, "Invalid crossover rate");
        ExitProgram(1);
    }

    // Check that the number of generations is greater than zero
    if (m_NumGenerationsMaximum <= 0) {
        LogError(ERR_FILE_IO, "Invalid number of generations");
        ExitProgram(1);
    }

    // Create the genes for the algorithm
    m_pGenes = new RealEncodedGene[m_pParamGroup->GetNumParams()];
    MEM_CHECK(m_pGenes);

    // Loop and fill the data
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        
        // Get the parameter from the list
        ParameterABC* test = m_pParamGroup->GetParamPtr(entryParameter);

        // Set the parameter values into the Gene 
        m_pGenes[entryParameter].SetValue(test->GetInitialValueTransformed());
        m_pGenes[entryParameter].SetUpr(test->GetUpperBoundTransformed());
        m_pGenes[entryParameter].SetLwr(test->GetLowerBoundTransformed());
    }
   
   IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory used by the GA and it's member variables
**************************************************************************************************************************************************************/
void GeneticAlgorithm::Destroy(void) {                                                 
                       
    delete m_pGenes;

    IncDtorCount();
}

/**************************************************************************************************************************************************************
CreateInitialSample()

Creates an initial sample for use in the genetic algorithm
**************************************************************************************************************************************************************/
std::vector<std::vector<double>> GeneticAlgorithm::CreateInitialSample(int sampleSize) {

    // Create the holder for the samples
    int numberOfParameters = m_pParamGroup->GetNumParams();
    std::vector<std::vector<double>> samples;
    
    // Generate the set of initial parameters
    if (m_InitType == LHS_INIT) {
        // Use Latin Hypercube to initalize the space
        // Create a new LHS object
        LatinHypercube *pLHS = new LatinHypercube(sampleSize, numberOfParameters, numberOfParameters);
        MEM_CHECK(pLHS);

        // Extract the bounds needed to create the LHS matrix
        double* lowerBounds = new double[numberOfParameters];
        double* upperBounds = new double[numberOfParameters];
        
        for (int i = 0; i < numberOfParameters; i++) {
            lowerBounds[i] = m_pGenes[i].GetLwr();
            upperBounds[i] = m_pGenes[i].GetUpr();
        }

        // Fill the array from the LHS object
        pLHS->CreateUniformSample(lowerBounds, upperBounds);
        samples = pLHS->GetSampleMatrix();
        
        // Cleanup the memory
        //delete pLHS;
        delete[] lowerBounds;
        delete[] upperBounds;

    } else if (m_InitType == RANDOM_INIT){
        // Use random values to initialize the space

        // Loop on each chromosome/gene and draw a random value for each.
        for (int entryChromosome = 0; entryChromosome < sampleSize; entryChromosome++) {
            // Create the vector for this chromosome of samples
            std::vector<double> temp;

            // Loop and fill the vector
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                temp.push_back(m_pGenes[entryParameter].GetRandomValue());
            }

            // Append the vecotr to the sample vector
            samples.push_back(temp);
        }
    }
    // todo: reenable 
    //else if (m_InitType == QUAD_TREE_INIT) {
    //    // Use quad trees to initialize the space
    //    // Create the sample holder
    //    samples = new double* [sampleSize];

    //    // Create the new QuadTree object
    //    QuadTree *m_pTrees = new QuadTree[numberOfParameters];

    //    // Set the tree values
    //    int lvl = 0;
    //    int idx = 0;

    //    // Loop over the tree and generate values
    //    for (int entryChromosome = 0; entryChromosome < sampleSize; entryChromosome++) {
    //        // Create the holder for this chromosome of samples
    //        samples[entryChromosome] = new double[numberOfParameters];

    //        // Fill the data into the trees
    //        for (int j = 0; j < numberOfParameters; j++) {
    //            double lwr = m_pGenes[j].GetLwr();
    //            double upr = m_pGenes[j].GetUpr();
    //            m_pTrees[j].Init(lwr, upr);
    //        }

    //        // Call the head of the tree
    //        double* pVals = GetTreeCombo(lvl, idx, m_pTrees, numberOfParameters);

    //        // Contine to loop on the tree structure
    //        if (pVals == NULL) {
    //            for (int j = 0; j < numberOfParameters; j++) { m_pTrees[j].Expand(); }
    //            lvl++;
    //            idx = 0;
    //            pVals = GetTreeCombo(lvl, idx, m_pTrees, numberOfParameters);
    //        }

    //        idx++;

    //        samples[entryChromosome] = pVals;
    //        delete[] pVals;
    //    }
    //}
    else {
        // Log an error
         // TODO: Add this
    }
 
    // Return to the calling function
    return samples;
    
}


/**************************************************************************************************************************************************************
Crossover()

Crosses over each chromsome of the population with the next one in the population, except those that are in the top <m_NumSurvivors>. Simplified compared 
to the original processes
**************************************************************************************************************************************************************/
void GeneticAlgorithm::Crossover(std::vector<double>& objectives, std::vector<double>& objectivesScratch, std::vector<std::vector<double>>& samples, 
                                 std::vector<std::vector<double>>& samplesScratch) {

    // Add the best back to the worker to maintain it in the population
    samplesScratch[0] = m_BestAlternative;             // Set the best alternative array into the new set
    objectivesScratch[0] = m_BestObjective;            // SEt the best alternative objective value into the new set

    // Find the best from the previous generation to maintain in the current generation
    std::vector<int> survivorIndices;

    if (m_NumSurvivors > 1) {
        // Initialize original index locations
        std::vector<size_t> idx(objectives.size());
        iota(idx.begin(), idx.end(), 0);

        // Sort indexes based on comparing values in objectives using std::stable_sort instead of std::sort
        // to avoid unnecessary index re-orderings when objectives contains elements of equal values 
        stable_sort(idx.begin(), idx.end(), [&objectives](size_t i1, size_t i2) {return objectives[i1] < objectives[i2]; });

        // Put the first values alternatives into the new alternatives that don't match the the best alternative
        int survivorCounter = 1;
        int indexCounter = 0;
        while (survivorCounter < m_NumSurvivors && indexCounter < m_NumPopulation) {
            // Attempt to add an entry to new alternatives vector
            // Test the current index to make sure it does not equal the best alternative
            if (!std::equal(m_BestAlternative.begin(), m_BestAlternative.end(), samples[indexCounter].begin())) {
                // Set alternative into the new sample array
                samplesScratch[survivorCounter] = samples[idx[indexCounter]];
                objectivesScratch[survivorCounter] = objectives[idx[indexCounter]];

                // Increment the survivor counter
                survivorCounter++;
            }

            // Increment the index counter
            indexCounter++;
        }
    }

    // Determine if the chromosomes will cross over
    for (int i = m_NumSurvivors; i < m_NumPopulation; i++) {
        // Draw a random value for crossing over
        double r = (double)MyRand() / (double)MY_RAND_MAX;

        // Determine if the chromosome should cross over
        if (r < m_CrossoverRate) {
            // Chromosome will cross over
            // Determine the alternatives that will cross over
            int crossoverTarget = (int)((double)MyRand() / (double)MY_RAND_MAX * (double)m_NumPopulation);
            int crossoverPartner = (int)((double)MyRand() / (double)MY_RAND_MAX * (double)m_NumPopulation);

            // Determine the crossover location
            int crossoverLocation = (int)((double)MyRand() / (double)MY_RAND_MAX * (double)m_pParamGroup->GetNumParams());

            if (m_pParamGroup->GetNumParams() > 1 && crossoverLocation == 0) {
                crossoverLocation = 1;
            }

            // Create a temporary holder for the data
            std::vector<double> temp;

            // Fill the temporary array up the the fill location from the target
            for (int entry = 0; entry < crossoverLocation; entry++) {
                temp.push_back(samples[crossoverTarget][entry]);
            }

            // Fill the temporary array up the the fill location from the partner
            for (int entry = crossoverLocation; entry < m_pParamGroup->GetNumParams(); entry++) {
                temp.push_back(samples[crossoverPartner][entry]);
            }
            
            // Set the vector into the new alternatives vector
            samplesScratch[i] = temp;


        } else {
            // Chromosome will not cross over. Set the chromosome into the scratch array
            int crossoverTarget = (int)((double)MyRand() / (double)MY_RAND_MAX * (double)m_NumPopulation);

            // Set the vector into the new alternatives vector
            samplesScratch[i] = samples[crossoverTarget];
        }
    }
}

/**************************************************************************************************************************************************************
Mutate()

Mutates individual chromsomes of the population according to a pre-established mutation rate.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::Mutate(std::vector<std::vector<double>>& samplesScratch) {

    // Define the variables
    double r, range, value;

    // Loop on each alternative
    for (int entryAlternative = m_NumSurvivors; entryAlternative < m_NumPopulation; entryAlternative++) {
        // Loop on each parameter
        for (int entryParam = 0; entryParam < m_pParamGroup->GetNumParams(); entryParam++) {
            
            // Calculate the range of the value
            range = m_pGenes[entryParam].GetUpr() - m_pGenes[entryParam].GetLwr();

            // Pull a random value
            r = (double)MyRand() / (double)MY_RAND_MAX;

            // Mutate if the value is less than the mutation rate
            if (r < m_MutationRate) {
                // Draw a random value
                r = (double)MyRand() / (double)MY_RAND_MAX;

                // Adjust the current value by the random value
                value = (r * range) + m_pGenes[entryParam].GetLwr();

                // Update the solution values
                m_pGenes[entryParam].SetValue(value);
                samplesScratch[entryAlternative][entryParam] = value;
            }
        }
    }
}


/**************************************************************************************************************************************************************
CreateSample()

Creates the next generation of the chromosome population using tourney selection, crossover, and mutation.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::CreateSample(std::vector<double>& objectives, std::vector<double>& objectivesScratch, std::vector<std::vector<double>>& samples, 
                                    std::vector<std::vector<double>>& samplesScratch) {

    // Crossover the alternatives
    Crossover(objectives, objectivesScratch, samples, samplesScratch);

    // Mutate the alternatives
    Mutate(samplesScratch);

}


/**************************************************************************************************************************************************************
FreezeGenes()

For each chromosome, randomly freeze the given number of genes so that they are at the current global optimal.
**************************************************************************************************************************************************************/
/*void GeneticAlgorithm::FreezeGenes(int numFreeze) {
    int np = m_pComm->GetParamGroupPtr()->GetNumParams();

    for (int i = m_NumSurvivors; i < m_PoolSize; i++) {
        SampleWithReplacement(-2, np);
        for (int j = 0; j < numFreeze; j++) {
            int k = SampleWithReplacement(1, np);
            m_pPool[i]->GetGenePtr(k)->SetValue(GetBestFit()->GetGenePtr(k)->GetValue());
        }
    }
}*/

/**************************************************************************************************************************************************************
CalcAvgFitness()

Calculates and returns the average fitness of the population. This parameter is used in the termination criteria of the genetic algorithm.
**************************************************************************************************************************************************************/
double GeneticAlgorithm::CalcMeanFitness(std::vector<double> objectives) {

    double avg = std::accumulate(objectives.begin(), objectives.end(), 0);
    avg = avg / (double)objectives.size();

    return avg;
} 

/**************************************************************************************************************************************************************
CalcMedianFitness()

Calculates and returns the median fitness of the population. This parameter is used in the termination criteria of the genetic algorithm.
**************************************************************************************************************************************************************/
double GeneticAlgorithm::CalcMedianFitness(std::vector<double> objectives) {
    
    double med = CalcMedian(objectives.data(), objectives.size());

    return med;
} 

/**************************************************************************************************************************************************************
EvalFitSuperMUSE()

Compute fitness of entire population using SuperMUSE. This routine interfaces with the RepeatTasker SuperMUSE program, which assigns model evaluations to
SuperMUSE clients on a first-come-first-served basis.
**************************************************************************************************************************************************************/
//void ChromosomePool::EvalFitSuperMUSE(void) {
//    double val;
//    bool bOk;
//    int pop_size;
//    int i;
//    ParameterGroup* pGroup;
//    SuperMUSE* pSMUSE = GetSuperMusePtr();
//
//    pop_size = m_PoolSize;
//
//    /* ----------------------------------------------------------------
//    Generate task file that describes the desired parallel evaluations.
//    This is somewhat analogous to the BcastPopulation() operation used
//    for MPI-parallel operations. Write the parameter values of each
//    population member as entries in the task file.
//
//    Entries are first accumlated into a temp file to prevent the
//    SuperMUSE RepeatTasker program from prematurely processing the task
//    file.
//    ---------------------------------------------------------------- */
//    for (i = 0; i < pop_size; i++)
//    {
//        //stuff the parameter group with values
//        pGroup = ConvertChromosome(m_pPool[i]);
//
//        //pass group to supermuse
//        pSMUSE->WriteTask(pGroup);
//    }/* end for() */
//
//    //Finish task file (this will cause RepeatTasker to begin processing the job)
//    pSMUSE->FinishTaskFile();
//
//    //wait for SuperMUSE to report back (via the success or error files)
//    bOk = pSMUSE->WaitForTasker();
//
//    if (bOk == false) //SuperMUSE failed
//    {
//        LogError(ERR_SMUSE, "Reverting to serial execution.");
//        DisableSuperMUSE();
//        EvalFitness();
//    }
//    else //SuperMUSE was successful
//    {
//        for (i = 0; i < pop_size; i++)
//        {
//            /* -----------------------------------------------
//            Stuff the parameter group with ith population
//            member. This ensures that each objective function
//            gets associated with the correct parameter values.
//            ------------------------------------------------ */
//            pGroup = ConvertChromosome(m_pPool[i]);
//
//            //stuff i-th result into chromosome pool
//            val = pSMUSE->GatherResult(i);
//            m_pPool[i]->SetFitness(-val);
//        }/* end for() */
//    }/* end else() */
//}/* end EvalFitSuperMUSE() */



/**************************************************************************************************************************************************************
WriteStartingMetrics()

Write out setup and metrics for the pool.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::WriteStartingMetrics(void) {
    // TODO: Update to C++

    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Log the algorithm setup information
    fprintf(pFile, "Population Size         : %d\n", m_NumPopulation);
    fprintf(pFile, "Mutation Rate           : %f\n", m_MutationRate);
    fprintf(pFile, "Crossover Rate          : %f\n", m_CrossoverRate);
    fprintf(pFile, "Number of Elites        : %d\n", m_NumSurvivors);
    fprintf(pFile, "Initialization Method   : ");
    if (m_InitType == RANDOM_INIT) { fprintf(pFile, "Random\n"); }
    else if (m_InitType == QUAD_TREE_INIT) { fprintf(pFile, "Quad-Tree\n"); }
    else if (m_InitType == LHS_INIT) { fprintf(pFile, "Latin Hypercube Sampling\n"); }
    else { fprintf(pFile, "Unknown\n\n"); }

    // Write the parameter to the file
    fprintf(pFile, "Run   "); // TODO: align columns 
    fprintf(pFile, "%-12s  ", "Objective");
    m_pParamGroup->Write(pFile, WRITE_BNR);
    fprintf(pFile, "Convergence\n");    

    // Close the log file
    fclose(pFile);
}

/**************************************************************************************************************************************************************
WriteEndingMetrics()

Write out setup and metrics for the algorithm.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::WriteEndingMetrics(void) {
    // TODO: Move htis to the write utility class
    // TODO: Update to C++
    
    // Open the log file
    char fileName[DEF_STR_SZ];
    FILE* pFile;
    sprintf(fileName, "OstOutput%d.txt", 0);
    pFile = fopen(fileName, "a");

    // Write the result information
    WriteOptimalToFileWithGroup2(pFile, m_pParamGroup, m_BestObjective);
    
    // Write the algorithm information
    fprintf(pFile, "\nAlgorithm Metrics\n");
    fprintf(pFile, "Algorithm               : GeneticAlgorithm\n");
    fprintf(pFile, "Desired Convergence Val : %E\n", m_StopVal);
    fprintf(pFile, "Actual Convergence Val  : %E\n", m_CurStop);
    fprintf(pFile, "Max Generations         : %d\n", m_NumGenerationsMaximum);
    fprintf(pFile, "Actual Generations      : %d\n", m_Generation);

    // Describe how the analysis resumed, if it was warm started
    if (m_bResumed) {
        // Generation the analysis resumed from, and the state of its checkpoint
        std::string text = std::format("Warm Start              : Resumed from generation {} ({})\n", m_ResumedGeneration,
                                       CheckpointStatusName(m_ResumedStatus));

        // Model solves needed to complete the resumed generation. Fewer than the unsolved members means solves were found in the cache.
        if (m_ResumedSolves >= 0) {
            text += std::format("Warm Start Model Solves : {} of {} alternatives solved to complete generation {}\n",
                                m_ResumedSolves, m_NumPopulation - m_ResumedFirstUnsolved, m_ResumedGeneration);
        }

        // Differences between the previous analysis and the current input file
        for (const std::string& note : m_WarmStartNotes) {
            text += std::format("Warm Start Note         : {}\n", note);
        }

        // Write the warm start description with the other algorithm metrics
        fputs(text.c_str(), pFile);
    }

    if (m_CurStop <= m_StopVal) {
        fprintf(pFile, "Algorithm successfully converged on a solution\n");
    }
    else {
        fprintf(pFile, "Algorithm failed to converge on a solution, more generations may be needed\n");
    }

    // Close the log file
    fclose(pFile);
}


/**************************************************************************************************************************************************************
WriteCheckpointPending()

Creates the checkpoint file of a generation with the pending state of the population. This is written after the members of the generation are created and
before they are evaluated, and holds:
- The settings of the analysis and the parameters with their bounds, used to reconcile changes to the input file when warm starting.
- The population state: the convergence value and the best solution of the previous generation.
- Each member's parameter values with its objective. The objective is known for the survivors carried from the previous generation, and infinite for the
  members still to be solved.
The section ends with EndPending, so a file that was interrupted while being written is recognized as incomplete and the previous generation is used instead.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::WriteCheckpointPending(int generation) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();
    const std::filesystem::path path = CheckpointPath(generation);

    // Create the file. A file already present is from an earlier, incomplete attempt at this generation of the same analysis, since a new analysis does not
    // start while checkpoint files from a previous analysis are present.
    std::ofstream file(path, std::ios::out | std::ios::trunc);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to write the genetic algorithm checkpoint {}", path.string()).c_str());
        return;
    }

    // Identify the file format and the generation
    file << std::format("{} {}\n", kCheckpointHeader, kCheckpointVersion);
    file << std::format("Generation {}\n", generation);
    file << "BeginPending\n";

    // Settings of the analysis, using the same keywords as the BeginGeneticAlg block of the input file
    file << std::format("PopulationSize {}\n", m_NumPopulation);              // Number of members
    file << std::format("MutationRate {}\n", m_MutationRate);                 // Mutation rate
    file << std::format("Survivors {}\n", m_NumSurvivors);                    // Number of best members kept unchanged
    file << std::format("CrossoverRate {}\n", m_CrossoverRate);               // Crossover rate
    file << std::format("NumGenerations {}\n", m_NumGenerationsMaximum);      // Maximum number of generations
    file << std::format("InitPopulationMethod {}\n", PopInitTypeName(m_InitType)); // Initialization method, by name
    file << std::format("ConvergenceVal {}\n", m_StopVal);                    // Convergence value that stops the analysis

    // Gather the parameter names and their bounds, in the order used by the member vectors
    std::string names;                                                           // Names, each preceded by a space
    std::vector<double> lowerBounds;                                             // Lower bounds, in the transformed space of the members
    std::vector<double> upperBounds;                                             // Upper bounds, in the transformed space of the members
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        // Add the parameter's name and bounds
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
        names += std::format(" {}", parameter->GetName());
        lowerBounds.push_back(parameter->GetLowerBoundTransformed());
        upperBounds.push_back(parameter->GetUpperBoundTransformed());
    }

    // Write the parameters and their bounds
    file << "Parameters" << names << '\n';
    file << "LowerBounds " << FormatRoundTrip(lowerBounds) << '\n';
    file << "UpperBounds " << FormatRoundTrip(upperBounds) << '\n';

    // Population state carried between generations
    file << std::format("Convergence {}\n", m_CurStop);

    // Best solution of the previous generation, which is empty before the initial population is evaluated (no space is written after the keyword then)
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative" << (m_BestAlternative.empty() ? "" : " ") << FormatRoundTrip(m_BestAlternative) << '\n';

    // Write each member on its own line, identified by its index in the population. The objective is written before the parameter values.
    file << "BeginMembers\n";
    for (int entryMember = 0; entryMember < m_NumPopulation; entryMember++) {
        file << std::format("Member {} {} {}\n", entryMember, m_Objectives[entryMember], FormatRoundTrip(m_Population[entryMember]));
    }
    file << "EndMembers\n";

    // Close the section, which marks the file as complete enough to resume from
    file << "EndPending\n";
    file.close();

    // A new generation has started, so the analysis is no longer marked as complete
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointEvaluated()

Appends the evaluated state of a generation to its checkpoint file, once the generation has been evaluated and recorded: the convergence value, the revised
best solution, and the objective of every member. The members are unchanged by the evaluation and are not repeated. The section ends with EndEvaluated; a
section without it is ignored when reading, so the generation is completed again.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::WriteCheckpointEvaluated(int generation) {

    const std::filesystem::path path = CheckpointPath(generation);

    // Append to the file written when the generation started
    std::ofstream file(path, std::ios::out | std::ios::app);
    if (!file) {
        // A checkpoint is not required to continue the analysis, so log the problem and carry on
        LogError(ERR_FILE_IO, std::format("Unable to update the genetic algorithm checkpoint {}", path.string()).c_str());
        return;
    }

    // Start on a new line in case an interrupted update left a partial line at the end of the file
    file << "\nBeginEvaluated\n";

    // Results of the evaluation
    file << std::format("Convergence {}\n", m_CurStop);
    file << std::format("BestObjective {}\n", m_BestObjective);
    file << "BestAlternative " << FormatRoundTrip(m_BestAlternative) << '\n';

    // Objective of every member, in the order of the members
    file << "Objectives " << FormatRoundTrip(m_Objectives) << '\n';

    // Close the section, which marks the generation as evaluated
    file << "EndEvaluated\n";
    file.close();

    // A completion marker written before this section no longer applies, since the generation was evaluated again after it
    m_bCheckpointComplete = false;
}

/**************************************************************************************************************************************************************
WriteCheckpointComplete()

Appends the completion marker to the checkpoint file of the final generation, once the solution loop has ended.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::WriteCheckpointComplete(int generation) {

    // Append to the checkpoint of the final generation
    std::ofstream file(CheckpointPath(generation), std::ios::out | std::ios::app);

    // Start on a new line in case an interrupted update left a partial line, then mark the analysis as complete
    if (file) {
        file << "\nComplete\n";
        m_bCheckpointComplete = true;
    }
}


/**************************************************************************************************************************************************************
Checkpoint reading helpers

Each function reads one line of a checkpoint file, given its keyword and the values that follow it, and returns false if the values are malformed.
**************************************************************************************************************************************************************/
namespace {

    /**************************************************************************************************************************************************************
    ReadMember()

    Reads a member line of the form "Member <index> <objective> <values>" into the entries for the member index, growing the targets if needed.
    **************************************************************************************************************************************************************/
    bool ReadMember(std::span<const std::string> values, std::vector<std::vector<double>>& members, std::vector<double>& objectives) {

        // The member index and objective come first, followed by the parameter values
        if (values.size() < 2) { return false; }
        const std::optional<int> index = ParseInt(values[0]);
        const std::optional<double> objective = ParseDouble(values[1]);
        std::optional<std::vector<double>> member = ParseDoubles(values.subspan(2));

        // The index must be valid and the objective and values must be numbers
        if (!index || *index < 0 || !objective || !member) { return false; }

        // Grow the targets together so that they stay aligned by member
        if (static_cast<int>(members.size()) <= *index) {
            members.resize(*index + 1);
            objectives.resize(*index + 1, kInfinity);
        }

        // Store the member
        members[*index] = std::move(*member);
        objectives[*index] = *objective;
        return true;
    }

    /**************************************************************************************************************************************************************
    ReadPendingValue()

    Reads a settings or population state line of the pending section into the checkpoint. Returns false if the keyword is unknown or the value is malformed.
    **************************************************************************************************************************************************************/
    bool ReadPendingValue(const std::string& key, std::span<const std::string> values, GaCheckpoint& checkpoint) {

        // Parameter names are kept as text
        if (key == "Parameters") {
            checkpoint.parameterNames.assign(values.begin(), values.end());
            return true;
        }

        // The initialization method is written by name
        if (key == "InitPopulationMethod") {
            const std::optional<int> initType = values.empty() ? std::nullopt : PopInitTypeFromName(values[0]);
            checkpoint.initType = initType.value_or(RANDOM_INIT);
            return initType.has_value();
        }

        // Lines holding one value per parameter. The best solution is empty before the initial population is evaluated.
        if (key == "LowerBounds" || key == "UpperBounds" || key == "BestAlternative") {
            std::optional<std::vector<double>> vector = ParseDoubles(values);
            if (!vector) { return false; }

            // Store the values in the matching field
            if (key == "LowerBounds") { checkpoint.lowerBounds = std::move(*vector); }
            else if (key == "UpperBounds") { checkpoint.upperBounds = std::move(*vector); }
            else { checkpoint.bestAlternative = std::move(*vector); }
            return true;
        }

        // All other lines hold a single number
        const std::optional<double> value = values.empty() ? std::nullopt : ParseDouble(values[0]);
        if (!value) { return false; }
        const double v = *value;

        // Settings of the analysis
        if (key == "PopulationSize") { checkpoint.populationSize = static_cast<int>(v); }               // Number of members
        else if (key == "MutationRate") { checkpoint.mutationRate = v; }                   // Mutation rate
        else if (key == "Survivors") { checkpoint.survivors = static_cast<int>(v); }       // Number of survivors
        else if (key == "CrossoverRate") { checkpoint.crossoverRate = v; }                 // Crossover rate
        else if (key == "NumGenerations") { checkpoint.numGenerations = static_cast<int>(v); }          // Maximum number of generations
        else if (key == "ConvergenceVal") { checkpoint.stopVal = v; }                      // Convergence value

        // Population state
        else if (key == "Convergence") { checkpoint.curStop = v; }                         // Convergence value
        else if (key == "BestObjective") { checkpoint.bestObjective = v; }                 // Objective of the best solution

        // The keyword is not part of the pending section
        else { return false; }
        return true;
    }

} // namespace


/**************************************************************************************************************************************************************
ReadCheckpointFile()

Reads one checkpoint file. Returns nothing if the file is not a checkpoint of this version, its pending section is incomplete or malformed, or the population
it holds is inconsistent.

An evaluated section is only used if it is complete, so a file that was interrupted while its evaluated section was being written is read as pending. If a
generation was evaluated again after such an interruption, the last complete evaluated section is used.
**************************************************************************************************************************************************************/
std::optional<GaCheckpoint> GeneticAlgorithm::ReadCheckpointFile(const std::filesystem::path& path) {

    // Open the file
    std::ifstream file(path);
    if (!file) { return std::nullopt; }

    // Sections of the file. Members are within the pending section.
    enum class Section { None, Pending, Members, Evaluated };

    // Values of an evaluated section, held until the section is known to be complete
    struct EvaluatedState {
        double curStop = 1000.0;                                                 // Convergence value
        double bestObjective = kInfinity;                                         // Objective of the best solution
        std::vector<double> bestAlternative;                                     // Best solution
        std::vector<double> objectives;                                          // Objective of each member
        bool valid = true;                                                       // false if any line of the section was malformed
    };

    // The checkpoint being read, which remembers where it came from
    GaCheckpoint checkpoint;
    checkpoint.file = path;

    // State of the reader
    Section section = Section::None;               // Section the current line belongs to
    bool pendingComplete = false;                  // true once a valid pending section has been closed
    bool pendingValid = true;                      // false if any line of the pending section was malformed
    std::optional<EvaluatedState> evaluated;       // Last complete, valid evaluated section
    EvaluatedState scratch;                        // Evaluated section being read
    bool complete = false;                         // true if the completion marker follows the last evaluated section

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

        // Generation number, which comes before the pending section
        } else if (key == "Generation" && section == Section::None) {
            const std::optional<int> generation = values.empty() ? std::nullopt : ParseInt(values[0]);
            if (!generation) { return std::nullopt; }
            checkpoint.generation = *generation;

        // Pending section markers. The section only counts if every line in it was valid.
        } else if (key == "BeginPending") {
            section = Section::Pending;                                          // Settings and population state follow
        } else if (key == "BeginMembers") {
            section = Section::Members;                                          // Member lines follow
        } else if (key == "EndMembers") {
            section = Section::Pending;                                          // Back to the rest of the pending section
        } else if (key == "EndPending") {
            pendingComplete = pendingValid;                                      // The section is usable if every line was valid
            section = Section::None;

        // Evaluated section markers. Each new section starts from empty, and is only kept once it is closed.
        } else if (key == "BeginEvaluated") {
            scratch = EvaluatedState{};                                          // Discard any earlier incomplete section
            section = Section::Evaluated;
        } else if (key == "EndEvaluated") {
            if (scratch.valid) { evaluated = scratch; }                          // Keep the section if every line was valid
            complete = false;                                                    // A completion marker must follow this section to count
            section = Section::None;

        // Completion marker, which only counts after a complete evaluated section
        } else if (key == "Complete") {
            complete = evaluated.has_value() && section == Section::None;

        // Values of the pending section
        } else if (section == Section::Pending) {
            pendingValid = pendingValid && ReadPendingValue(key, values, checkpoint);

        // Members of the pending section
        } else if (section == Section::Members) {
            pendingValid = pendingValid && key == "Member" && ReadMember(values, checkpoint.members, checkpoint.objectives);

        // Values of the evaluated section
        } else if (section == Section::Evaluated) {
            if (key == "BestAlternative" || key == "Objectives") {
                // Lines holding a list of numbers: one per parameter, or one per member
                std::optional<std::vector<double>> vector = ParseDoubles(values);
                scratch.valid = scratch.valid && vector.has_value();
                if (vector && key == "BestAlternative") { scratch.bestAlternative = std::move(*vector); }
                else if (vector) { scratch.objectives = std::move(*vector); }
            } else {
                // The remaining lines hold a single number
                const std::optional<double> value = values.empty() ? std::nullopt : ParseDouble(values[0]);
                scratch.valid = scratch.valid && value.has_value();
                if (key == "Convergence") { scratch.curStop = value.value_or(0.0); }
                else if (key == "BestObjective") { scratch.bestObjective = value.value_or(kInfinity); }
                else { scratch.valid = false; }
            }

        // Unexpected content before the pending section is complete means the file is not a usable checkpoint. Afterwards, it is left from an
        // interrupted update and is ignored.
        } else if (!pendingComplete) {
            return std::nullopt;
        }
    }

    // The file must be this version of the format, with a complete pending section
    if (checkpoint.version != kCheckpointVersion || !pendingComplete) { return std::nullopt; }

    // Apply the last complete evaluated section, which replaces the pending convergence value, best solution and objectives
    if (evaluated) {
        checkpoint.status = complete ? GaCheckpointStatus::Complete : GaCheckpointStatus::Evaluated;

        // Results of the evaluation replace the values carried from the previous generation
        checkpoint.curStop = evaluated->curStop;
        checkpoint.bestObjective = evaluated->bestObjective;
        checkpoint.bestAlternative = std::move(evaluated->bestAlternative);
        checkpoint.objectives = std::move(evaluated->objectives);
    }

    // Sizes the population must have
    const std::size_t numberOfParameters = checkpoint.parameterNames.size();
    const std::size_t populationSize = checkpoint.populationSize;
    const auto sized = [numberOfParameters](const std::vector<double>& vector) { return vector.size() == numberOfParameters; };

    // Every vector must hold one value per parameter, and there must be one member and one objective per member
    const bool consistent =
        numberOfParameters > 0 && populationSize > 0 &&                                                            // A population and parameters exist
        checkpoint.lowerBounds.size() == numberOfParameters && checkpoint.upperBounds.size() == numberOfParameters && // Bounds of every parameter
        checkpoint.members.size() == populationSize && std::ranges::all_of(checkpoint.members, sized) &&           // Values for every member
        checkpoint.objectives.size() == populationSize &&                                                          // An objective for every member
        (checkpoint.bestAlternative.empty() || sized(checkpoint.bestAlternative)) &&                               // A complete best solution, if any
        (checkpoint.status == GaCheckpointStatus::Pending || !checkpoint.bestAlternative.empty());                 // A best solution once evaluated

    // Reject an inconsistent population
    if (!consistent) { return std::nullopt; }

    // Return the checkpoint to the calling function
    return checkpoint;
}

/**************************************************************************************************************************************************************
CheckpointsExist()

Returns true if checkpoint files of a genetic algorithm analysis are in the working directory.
**************************************************************************************************************************************************************/
bool GeneticAlgorithm::CheckpointsExist() {
    return !ListNumberedFiles(kCheckpointStem, kCheckpointExtension).empty();
}

/**************************************************************************************************************************************************************
CheckpointFilePattern()

Returns the pattern of the checkpoint file names, OstGaGeneration_<generation>.txt, for messages to the user.
**************************************************************************************************************************************************************/
std::string GeneticAlgorithm::CheckpointFilePattern() {
    return std::format("{}<generation>{}", kCheckpointStem, kCheckpointExtension);
}

/**************************************************************************************************************************************************************
ReadLatestCheckpoint()

Reads the checkpoint of the most recent generation. If that file is incomplete or unreadable, for example because the analysis was interrupted while it was
being written, the checkpoint of the previous generation is used instead. Returns nothing if no usable checkpoint is found.
**************************************************************************************************************************************************************/
std::optional<GaCheckpoint> GeneticAlgorithm::ReadLatestCheckpoint() {

    // Find the checkpoint files and order them from the most recent generation
    std::vector<std::pair<int, std::filesystem::path>> files = ListNumberedFiles(kCheckpointStem, kCheckpointExtension);
    std::ranges::sort(files, std::ranges::greater{}, &std::pair<int, std::filesystem::path>::first);

    // Use the most recent file that can be read and agrees with its file name
    for (const auto& [generation, path] : files) {
        std::optional<GaCheckpoint> checkpoint = ReadCheckpointFile(path);
        if (checkpoint && checkpoint->generation == generation) {
            return checkpoint;
        }

        // Report the skipped file so the user knows which generation was used
        std::cout << std::format("Warm start: skipping incomplete checkpoint {}", path.filename().string()) << std::endl;
    }

    // No usable checkpoint was found
    return std::nullopt;
}

/**************************************************************************************************************************************************************
StartAnalysis()

Starts a new analysis. The initial population is created, with the initial parameter values as the first member, and is checkpointed as the pending state of
generation 0. The population is evaluated by Optimize().
**************************************************************************************************************************************************************/
void GeneticAlgorithm::StartAnalysis() {

    // Write the information to the primary log file
    WriteSetup2("GeneticAlgorithm", m_ExecCmd, m_pObjFunc->GetObjFuncStr(), m_pParamGroup->GetNumParams(), m_pParamGroup->GetNumTiedParams(), GetNumObservations());
    WriteStartingMetrics();

    // Initialize the sample matrix for the first solve
    std::vector<double> initialConditions;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        initialConditions.push_back(m_pParamGroup->GetParamPtr(entryParameter)->GetInitialValueTransformed());
    }

    // Generate the remaining members, then add the initial conditions as the first member
    m_Population = CreateInitialSample(m_NumPopulation - 1);
    m_Population.insert(m_Population.begin(), initialConditions);

    // No member has been solved yet
    m_Objectives = std::vector<double>(m_NumPopulation, kInfinity);

    // Checkpoint the initial population as generation 0
    WriteCheckpointPending(0);
}

/**************************************************************************************************************************************************************
RestoreCheckpoint()

Restores the population from a checkpoint. The parameters must match the current setup, otherwise the analysis stops with an error. Other differences are
reconciled and reported:
- Algorithm settings (generations, rates, survivors, initialization method, convergence value) take their values from the current input file.
- A larger population is filled with new members, created with the current initialization method. A smaller population keeps the members with the best
  objectives.
- If the parameter bounds changed, members are moved inside the new bounds. A member that had to be moved is no longer a solved point, so its objective is
  reset, and the best solution is replaced by the best remaining member if it fell outside the new bounds.

Members without an objective are solved by Optimize() before the analysis continues, starting from the first such member.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::RestoreCheckpoint(GaCheckpoint checkpoint) {

    const int numberOfParameters = m_pParamGroup->GetNumParams();

    // Reports a difference to the console and keeps it for the ending metrics
    const auto note = [this](std::string text) {
        std::cout << "Warm start: " << text << std::endl;
        m_WarmStartNotes.push_back(std::move(text));
    };

    std::cout << std::format("Warm start: resuming from {} ({})", checkpoint.file.filename().string(), CheckpointStatusName(checkpoint.status)) << std::endl;

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameters
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // The parameters must be the same, in the same order, for the member vectors to have the same meaning
    if (checkpoint.parameterNames != ParameterNames()) {
        StopWithError(std::format("The parameters in {} do not match the parameters in the input file. Warm start requires the same parameters, in the "
                                  "same order, as the previous analysis.", checkpoint.file.filename().string()), ERR_MISMATCH);
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Settings. The current values from the input file are used, and any change is reported.
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Number of generations and convergence value, which decide when the analysis ends
    if (checkpoint.numGenerations != m_NumGenerationsMaximum) {
        note(std::format("NumGenerations changed from {} to {}", checkpoint.numGenerations, m_NumGenerationsMaximum));
    }
    if (checkpoint.stopVal != m_StopVal) {
        note(std::format("ConvergenceVal changed from {} to {}", checkpoint.stopVal, m_StopVal));
    }

    // Rates and survivors used to create the next generation
    if (checkpoint.mutationRate != m_MutationRate) {
        note(std::format("MutationRate changed from {} to {}", checkpoint.mutationRate, m_MutationRate));
    }
    
    if (checkpoint.crossoverRate != m_CrossoverRate) {
        note(std::format("CrossoverRate changed from {} to {}", checkpoint.crossoverRate, m_CrossoverRate));
    }
    
    if (checkpoint.survivors != m_NumSurvivors) {
        note(std::format("Survivors changed from {} to {}", checkpoint.survivors, m_NumSurvivors));
    }

    // Initialization method, used for any members added below
    if (checkpoint.initType != m_InitType) {
        note(std::format("InitPopulationMethod changed from {} to {}", PopInitTypeName(checkpoint.initType), PopInitTypeName(m_InitType)));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Population state
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Progress of the analysis. The generation counter holds the number of generations evaluated, so an evaluated generation is counted.
    m_Generation = (checkpoint.status == GaCheckpointStatus::Pending) ? checkpoint.generation : checkpoint.generation + 1;
    m_CurStop = checkpoint.curStop;

    // Best solution
    m_BestObjective = checkpoint.bestObjective;
    m_BestAlternative = std::move(checkpoint.bestAlternative);

    // Members and their objectives
    m_Population = std::move(checkpoint.members);
    m_Objectives = std::move(checkpoint.objectives);

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Population size
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    const int savedPopulationSize = static_cast<int>(m_Population.size());
    if (m_NumPopulation > savedPopulationSize) {
        // Add new members, created with the current initialization method. They are solved before the analysis continues.
        for (std::vector<double>& member : CreateInitialSample(m_NumPopulation - savedPopulationSize)) {
            m_Population.push_back(std::move(member));
            m_Objectives.push_back(kInfinity);
        }

        // Report the added members
        note(std::format("PopulationSize changed from {} to {}; {} members were added", savedPopulationSize, m_NumPopulation,
                         m_NumPopulation - savedPopulationSize));

    } else if (m_NumPopulation < savedPopulationSize) {
        // Rank the members by objective. Members without an objective rank last, in their original order.
        std::vector<int> keep(savedPopulationSize);
        std::iota(keep.begin(), keep.end(), 0);
        std::ranges::stable_sort(keep, std::ranges::less{}, [this](int index) { return m_Objectives[index]; });

        // Keep the best ranked members, in their original order
        keep.resize(m_NumPopulation);
        std::ranges::sort(keep);

        // Reduce the members and their objectives to the kept members
        std::vector<std::vector<double>> keptMembers;
        std::vector<double> keptObjectives;
        for (const int index : keep) {
            keptMembers.push_back(std::move(m_Population[index]));
            keptObjectives.push_back(m_Objectives[index]);
        }
        m_Population = std::move(keptMembers);
        m_Objectives = std::move(keptObjectives);

        // Report the removed members
        note(std::format("PopulationSize changed from {} to {}; {} members were removed", savedPopulationSize, m_NumPopulation,
                         savedPopulationSize - m_NumPopulation));
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Parameter bounds
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Compare the current bounds with the bounds of the previous analysis
    std::vector<double> lowerBounds(numberOfParameters);                         // Current lower bounds (transformed)
    std::vector<double> upperBounds(numberOfParameters);                         // Current upper bounds (transformed)
    bool boundsChanged = false;                                                  // true if any parameter's bounds changed
    
    for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        // Get the current bounds of the parameter
        ParameterABC* parameter = m_pParamGroup->GetParamPtr(entryParameter);
        lowerBounds[entryParameter] = parameter->GetLowerBoundTransformed();
        upperBounds[entryParameter] = parameter->GetUpperBoundTransformed();

        // Report each parameter whose bounds changed
        if (lowerBounds[entryParameter] != checkpoint.lowerBounds[entryParameter] || upperBounds[entryParameter] != checkpoint.upperBounds[entryParameter]) {
            // Remember that the population must be moved inside the new bounds, and report the change
            boundsChanged = true;
            note(std::format("Bounds of {} changed from [{}, {}] to [{}, {}]", checkpoint.parameterNames[entryParameter],
                             checkpoint.lowerBounds[entryParameter], checkpoint.upperBounds[entryParameter],
                             lowerBounds[entryParameter], upperBounds[entryParameter]));
        }
    }

    if (boundsChanged) {
        // Moves a vector inside the current bounds and reports if any value was moved
        const auto clampToBounds = [&](std::vector<double>& values) {
            bool moved = false;
            for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
                // Clamp the value and note if it had to move
                const double clamped = std::clamp(values[entryParameter], lowerBounds[entryParameter], upperBounds[entryParameter]);
                moved = moved || (clamped != values[entryParameter]);
                values[entryParameter] = clamped;
            }
            return moved;
        };

        // A member that had to be moved was never solved at its new position, so its objective is reset
        for (std::size_t entryMember = 0; entryMember < m_Population.size(); entryMember++) {
            if (clampToBounds(m_Population[entryMember])) {
                m_Objectives[entryMember] = kInfinity;
            }
        }

        // Check the best solution against the bounds, using a copy so that the original is only replaced if it is outside them
        if (std::vector<double> best = m_BestAlternative; !best.empty() && clampToBounds(best)) {
            m_BestAlternative.clear();
            m_BestObjective = kInfinity;

            // Use the best remaining member, if any member still has an objective
            GetBestSingleObjective(m_Objectives, m_BestObjectiveIteration, m_BestObjectiveIndexIteration);

            // An infinite objective means no member has an objective, so the best stays empty until the members are solved
            if (std::isfinite(m_BestObjectiveIteration)) {
                m_BestObjective = m_BestObjectiveIteration;
                m_BestAlternative = m_Population[m_BestObjectiveIndexIteration];
            }
            note("The previous best solution is outside the new bounds and was replaced");
        }
    }

    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    // Record how the analysis resumed, for Optimize() and the ending metrics
    //---------------------------------------------------------------------------------------------------------------------------------------------------------
    m_bResumed = true;
    m_ResumedGeneration = checkpoint.generation;
    m_ResumedStatus = checkpoint.status;
    m_bCheckpointComplete = (checkpoint.status == GaCheckpointStatus::Complete);

    // Members are solved from the first member without an objective. A pending generation is always completed, so that it is evaluated and recorded, even
    // if every member already has an objective. An evaluated generation only needs solving if a member is without an objective.
    const int firstUnsolved = LeadingSolvedCount(m_Objectives);
    if (checkpoint.status == GaCheckpointStatus::Pending || firstUnsolved < m_NumPopulation) {
        m_ResumedFirstUnsolved = firstUnsolved;
    }
}

/**************************************************************************************************************************************************************
CreateNextGeneration()

Replaces the population with the next generation, created from the current population by crossover and mutation. The survivors keep their objectives, and the
other members have no objective until they are solved.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::CreateNextGeneration() {

    // Create a scratch arrays to hold the updated data
    std::vector<std::vector<double>> samplesScratch = \
        std::vector<std::vector<double>>(m_NumPopulation, std::vector<double>(m_pParamGroup->GetNumParams(), 0));
    std::vector<double> objectivesScratch = std::vector<double>(m_NumPopulation, kInfinity);

    // Update the scratch array
    CreateSample(m_Objectives, objectivesScratch, m_Population, samplesScratch);

    // Swap the alternative arrays
    m_Population.swap(samplesScratch);
    m_Objectives.swap(objectivesScratch);
}

/**************************************************************************************************************************************************************
EvaluateGeneration()

Evaluates the members of the population from firstUnsolved onwards, revises the best solution, updates the convergence value, and records the result as the
given generation. Members before firstUnsolved keep their known objectives. The record is skipped if writeRecord is false, which is used when a resumed
generation was already recorded before the analysis was interrupted.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::EvaluateGeneration(int generation, int firstUnsolved, bool writeRecord) {

    // Evaluate the fitness of the members that are not yet solved
    ManageSingleObjectiveIterations(m_Population, firstUnsolved, m_pParamGroup->GetNumParams(), m_Objectives);

    // Compute the best and median
    GetBestSingleObjective(m_Objectives, m_BestObjectiveIteration, m_BestObjectiveIndexIteration);
    double medianObjective = CalcMedianFitness(m_Objectives);

    // Set the best alternative from the index
    if (m_BestAlternative.empty() || m_BestObjectiveIteration < m_BestObjective) {
        m_BestObjective = m_BestObjectiveIteration;
        m_BestAlternative = m_Population[m_BestObjectiveIndexIteration];
    }

    // Compute the convergence value. This follows the best update so that it compares against the current best objective.
    m_CurStop = CalculateConvergence(medianObjective);

    // Set the best values into the parameter group, which is used when the generation is recorded
    for (int entryParam = 0; entryParam < m_pParamGroup->GetNumParams(); entryParam++) {
        m_pParamGroup->GetParamPtr(entryParam)->SetEstimatedValueTransformed(m_BestAlternative[entryParam]);
    }

    // Record the generation in the output file, unless it is already recorded
    if (writeRecord) {
        WriteRecord2(generation, m_BestObjective, m_CurStop, m_pObsGroup, m_pObjFunc, m_pParamGroup);
    }

    // Count the evaluated generation
    m_Generation = generation + 1;
}

/**************************************************************************************************************************************************************
Optimize()

Minimize the objective function using the GA.

The population is checkpointed every generation. When warm starting, the previous model solves are loaded into the cache, the population is restored from the
most recent checkpoint, and members without an objective (those of a generation that was interrupted before it was fully evaluated, or added or moved by
changes to the input file) are solved before the solution loop resumes. The cache is only checked if caching is enabled in the input file; otherwise those
members are solved again in full.

Checkpoint files are never deleted. A new analysis (without warm start) stops with an error if checkpoint files from a previous analysis are present, so that
they are neither overwritten nor mistaken for checkpoints of the new analysis.
**************************************************************************************************************************************************************/
void GeneticAlgorithm::Optimize(void) {

    // Get MPI information
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Fill the solve counter with zeros
    std::vector<int> solveCounts(numberOfMpiProcesses, 0);

    // Perform initial warm start recovery, if needed
    std::optional<GaCheckpoint> checkpoint;

    if (m_bWarmStart) {
        // Find the most recent checkpoint of the previous analysis. Warm start cannot continue without one.
        checkpoint = ReadLatestCheckpoint();
        if (!checkpoint) {
            StopWithError(std::format("Warm start requested, but no genetic algorithm checkpoint ({}) was found in {}. Warm start requires a previous analysis "
                                      "run with checkpointing.", CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
        }

        // Recover the previous model solves, so that the solve counters continue and the solves are in the cache
        solveCounts = RestorePreviousSolves();

    } else if (CheckpointsExist()) {
        // A new analysis would overwrite the checkpoints of a previous analysis, and any it did not overwrite could later be mistaken for this one.
        // Checkpoint files are never deleted or overwritten by a new analysis, so stop before anything is written and let the user decide.
        StopWithError(std::format("Checkpoint files from a previous genetic algorithm analysis ({}) were found in {}. To resume that analysis, set "
                                  "OstrichWarmStart to yes. To start a new analysis, move or delete these files first.",
                                  CheckpointFilePattern(), std::filesystem::current_path().string()), ERR_FILE_IO);
    }

    // Initialize the workers
    ConfigureWorkers(solveCounts);

    if (m_bWarmStart) {
        // Restore the population from the checkpoint, reconciling any changes to the input file
        RestoreCheckpoint(std::move(*checkpoint));

        // Solve the members without an objective. Members solved before the interruption are found in the cache if caching is enabled.
        if (m_ResumedFirstUnsolved >= 0) {
            const int solvesBefore = m_NumSolves;
            EvaluateGeneration(m_ResumedGeneration, m_ResumedFirstUnsolved, !IsIterationRecorded(m_ResumedGeneration));

            // Count the solves needed to complete the generation, for the ending metrics, then mark the generation as evaluated
            m_ResumedSolves = m_NumSolves - solvesBefore;
            WriteCheckpointEvaluated(m_ResumedGeneration);
        }

    } else {
        // Start a new analysis, then evaluate and record the initial population as generation 0
        StartAnalysis();
        EvaluateGeneration(0, 0, true);
        WriteCheckpointEvaluated(0);
    }

    // Enter the solution loop. A resumed analysis that was evaluated or complete continues directly from here.
    while (m_NumGenerationsMaximum > m_Generation && m_CurStop >= m_StopVal) {

        // Create the next generation by crossover and mutation
        CreateNextGeneration();

        // Checkpoint the new members, then evaluate and record them. The survivors are not solved again, as their objectives are known.
        const int generation = m_Generation;
        WriteCheckpointPending(generation);
        EvaluateGeneration(generation, m_NumSurvivors, true);
        WriteCheckpointEvaluated(generation);
    }

    // Mark the final checkpoint as the end of the analysis, unless a resumed analysis was already complete and made no further generations
    if (!m_bCheckpointComplete) {
        WriteCheckpointComplete(m_Generation - 1);
    }

    // Terminate the secondary workers and let the clean up.
    TerminateWorkers();

    //write algorithm metrics
    WriteEndingMetrics();

}

/**************************************************************************************************************************************************************
GA_Program()

Calibrate the model using the GA.
**************************************************************************************************************************************************************/
void GA_Program(int argC, StringType argV[]) {

   // Get the rank of the process
   int rank;
   MPI_Comm_rank(MPI_COMM_WORLD, &rank);

   // Determine behavior based on the rank
   if (rank == 0) {
       // This is the primary worker. Setup the algorithm and call the processing routine
       // Create the genetice agorithm
       GeneticAlgorithm *GA = new GeneticAlgorithm();

       // Begin the primary worker operations. This transfers information to the secondary workers
       // and manages the solution process
       GA->Optimize();

   } else {
       // This is a secondary worker. Create the secondary worker and call the work routine
       // Create and setup the secondary worker, telling it to configure from MPI
       ModelWorker worker = ModelWorker(true);

       // Start the work in the processor 
       worker.WorkMPI();

       // Tear-down is triggered by the primary worker. Perform any additional cleanup actions
   }
} 


