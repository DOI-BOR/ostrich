/**************************************************************************************************************************************************************
Algorithm

The base class from which every search and analysis program inherits. See Algorithm.h for the order in which a program uses it.

The file follows the order of the header:
1. Construction: reading the model setup from the input file and creating the model components
2. Model components and the objective function
3. Worker setup and shutdown
4. Worker configuration: the model setup sent to each worker
5. Solving alternatives: handing them to the workers, collecting the results, the cache and preserving the best model
6. Warm start
7. Disabled functions, kept for reference
**************************************************************************************************************************************************************/

#include "Algorithm.h"

#include <array>
#include <charconv>
#include <fstream>
#include <iterator>
#include <limits>
#include <locale>
#include <optional>
#include <sstream>
#include <string_view>


namespace {

// Value used to flag alternatives that were not (or could not be) solved
constexpr double kInfinity = std::numeric_limits<double>::infinity();

/**************************************************************************************************************************************************************
NextFileName()

Reads a file name starting at 'pos'. File names can contain spaces and end at a tab, a ';', the end of the line, or a carriage return / line feed.
On return 'pos' is positioned after the name (and after the ';' separator, if present).
**************************************************************************************************************************************************************/
std::string NextFileName(std::string_view text, std::size_t& pos) {
    // Skip leading whitespace and separators
    while (pos < text.size() && (IsWhitespace(text[pos]) || text[pos] == ';')) {
        pos++;                                      // Not part of the name
    }

    // Read until a non-space whitespace character or a separator is reached. Spaces are kept because a name may contain them.
    const std::size_t start = pos;                  // First character of the name
    while (pos < text.size() && (text[pos] == ' ' || !IsWhitespace(text[pos])) && text[pos] != ';') {
        pos++;                                      // Still within the name
    }

    // Copy the name out of the line
    std::string name(text.substr(start, pos - start));

    // Trim trailing spaces (required for Linux compatibility)
    name.erase(name.find_last_not_of(' ') + 1);

    // Skip past the separator to prevent future parse errors
    if (pos < text.size() && text[pos] == ';') {
        pos++;                                      // The next name starts after the ';'
    }

    // Return the name; 'pos' now points to the rest of the line
    return name;
}

/**************************************************************************************************************************************************************
NumberOfProcesses()

Returns the number of MPI processes. Rank 0 is the primary worker; ranks 1 and up are the secondary workers.
**************************************************************************************************************************************************************/
int NumberOfProcesses() {
    // Ask MPI for the size of the communicator that holds every process
    int numberOfMpiProcesses = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Includes the primary worker
    return numberOfMpiProcesses;
}

/**************************************************************************************************************************************************************
SendString()

Sends a string, including its terminating null, to an MPI worker.
**************************************************************************************************************************************************************/
void SendString(std::string text, int workerRank, int tag) {
    // The +1 sends the terminating null, which the worker uses to find the end of the string
    MPI_Send(text.data(), static_cast<int>(text.size()) + 1, MPI_CHAR, workerRank, tag, MPI_COMM_WORLD);
}

/**************************************************************************************************************************************************************
SendInteger()

Sends one integer to an MPI worker.
**************************************************************************************************************************************************************/
void SendInteger(int value, int workerRank, int tag) {
    // Blocking send of a single int; returns once the buffer can be reused
    MPI_Send(&value, 1, MPI_INT, workerRank, tag, MPI_COMM_WORLD);
}

/**************************************************************************************************************************************************************
PreserveMode()

Returns the code a worker uses for a model preservation option: 0 if the model is not preserved, 1 if it is preserved by copying the whole worker directory,
and 2 if it is preserved by a custom script.
**************************************************************************************************************************************************************/
int PreserveMode(bool enabled, const std::string& command) {
    if (!enabled) {
        return 0;                                   // Not preserved
    }
    return command.empty() ? 1 : 2;                 // Standard full archive, or the custom script
}

/**************************************************************************************************************************************************************
SendPreserveMode()

Sends a model preservation option to a secondary worker: the code from PreserveMode(), followed by the script when a custom script is used.
**************************************************************************************************************************************************************/
void SendPreserveMode(int workerRank, int mode, const std::string& command) {
    // The mode always comes first, so the worker knows if a script follows
    SendInteger(mode, workerRank, tag_archive);

    // Only the custom script mode needs the script itself
    if (mode == 2) {
        SendString(command, workerRank, tag_archive);
    }
}

} // namespace


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

1. CONSTRUCTION

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
Algorithm()

Reads the model setup from the input file and creates the parameter group, the observation group and the objective function. The input file must contain
the file pairs and the model executable; everything else is optional.
**************************************************************************************************************************************************************/
Algorithm::Algorithm() {

    // Get the current directory and the input filename
    const std::string inFileName = GetInFileName();
    UnmoveableString exeDirName = GetExeDirName();      // Shared buffer; ReadModelSubdirectory() may overwrite it

    // Read the input file into memory
    ConfigFile config(inFileName, "Algorithm::CTOR");

    // Check the input file for critical entries which have no reasonable defaults. Find() stops the program if an entry is missing.
    config.Find("BeginFilePairs");
    config.Find("EndFilePairs");
    config.Rewind();                                    // ModelExecutable may appear before the file pairs
    config.Find("ModelExecutable");

    // Read the model setup. The order matters: the extra directories depend on the model subdirectory.
    ReadModelSubdirectory(config, exeDirName);          // Where the model runs
    ReadModelExecutable(config);                        // How the model runs
    ReadFilePairs(config);                              // Templates and the model files they create
    ReadExtraFiles(config);                             // Extra files copied to each worker
    ReadExtraDirectories(config, exeDirName);           // Extra directories copied to each worker
    ReadSolutionOptions(config);                        // Optional settings

    // Create the parameters, observations and objective function. This must follow ReadSolutionOptions(), which picks the objective function.
    CreateModelComponents();

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Initialize surrogate models, if the surrogate-based approach is enabled.
    --------------------------------------------------------------------------------------------------------------------------
    */
    // todo: reenable this functionality
    /*if (m_bUseSurrogates == true) {
        m_pDecision = new DecisionModule((ModelABC*)this);
    }

    CheckGlobalSensitivity();

    config.Rewind();
    if (config.Check("BeginParameterCorrection")) {
        m_pParameterCorrection = new ParameterCorrection(m_pParamGroup);
    }
    */

    // Record the construction for the memory leak report
    IncCtorCount();
}

/**************************************************************************************************************************************************************
Destroy()

Frees the model components.
**************************************************************************************************************************************************************/
void Algorithm::Destroy() {
    // Model components
    delete m_pObsGroup;                                 // Null unless the objective function compares observations
    delete m_pParamGroup;
    delete m_pParameterCorrection;                      // Null unless parameter corrections are enabled
    delete m_pObjFunc;

    // Nothing is left to preserve once the components are gone
    m_bPreserveModelBest = false;

    // Surrogate model decision module (null while surrogates are disabled)
    delete m_pDecision;

    // Free the list of extra files (todo: m_pFileCleanupList->Cleanup(GetExeDirName(), m_DirPrefix, 0) is disabled)
    delete m_pFileCleanupList;

    // Clean up the diskless data, if any. Null arguments tell these functions to free their storage.
    DisklessIsotherm(nullptr, nullptr);
    DisklessMcCammon(nullptr, nullptr);

    // Record the destruction for the memory leak report
    IncDtorCount();
}

/**************************************************************************************************************************************************************
ReadModelSubdirectory()

Reads the directory in which the model is run (ModelSubdir, or ModelSubDir). It is stored as the stem of the worker directories, and into the shared
executable directory buffer. Without the setting, the model runs in the current directory.
**************************************************************************************************************************************************************/
void Algorithm::ReadModelSubdirectory(ConfigFile& config, UnmoveableString exeDirName) {

    // Accept either capitalization of the keyword
    config.Rewind();
    std::optional<std::string> subdirLine = config.Check("ModelSubdir");
    if (!subdirLine) {
        // Try the alternate capitalization
        subdirLine = config.Check("ModelSubDir");
    }

    // Nothing to do if the setting is absent
    if (!subdirLine) {
        return;
    }

    // The directory follows the 11 character token
    const std::string line = Trimmed(*subdirLine);
    if (line.size() < 12) {
        // The keyword is present but no directory follows it
        LogError(ERR_IN_PARSE, "Bad ModelSubdir");
        ExitProgram(1);
    }

    // Everything after the token is the directory name
    std::string subdir = Trimmed(std::string_view(line).substr(11));

    // Strip surrounding quotes, which allow the name to contain spaces
    if (subdir.starts_with('"')) { subdir.erase(0, 1); }
    if (subdir.ends_with('"')) { subdir.pop_back(); }
    subdir = Trimmed(subdir);                           // Spaces inside the quotes

    // Store into the shared executable directory buffer, truncating to its size and terminating it
    const std::size_t count = subdir.copy(exeDirName, DEF_STR_SZ - 1);
    exeDirName[count] = '\0';

    // Each worker appends its rank to this prefix to name its directory
    m_DirPrefix = subdir;
}

/**************************************************************************************************************************************************************
ReadModelExecutable()

Reads the command that solves the model (ModelExecutable). The command may contain spaces.
**************************************************************************************************************************************************************/
void Algorithm::ReadModelExecutable(ConfigFile& config) {
    // The keyword was checked by the constructor, so Find() will succeed
    config.Rewind();
    const std::string execLine = config.Find("ModelExecutable");

    // The command follows the first space or tab after the token
    const std::size_t tokenStart = execLine.find_first_not_of(" \t");                // Start of the keyword
    const std::size_t tokenEnd = execLine.find_first_of(kWhitespace, tokenStart);   // End of the keyword
    if (tokenEnd == std::string::npos || execLine[tokenEnd] == '\r' || execLine[tokenEnd] == '\n') {
        // The line ends after the keyword, so there is no command
        LogError(ERR_FILE_IO, "Model() : Unexpected end of input");
        ExitProgram(1);
    }

    // Read the (possibly space-containing) executable name, starting after the keyword
    std::size_t execPos = tokenEnd;
    m_ExecCmd = NextFileName(execLine, execPos);
}

/**************************************************************************************************************************************************************
ReadFilePairs()

Reads the file pairs: each line holds a template file and the model input file created from it, separated by a ';' or a tab. File names may be long and
contain spaces, so the full path is kept.
**************************************************************************************************************************************************************/
void Algorithm::ReadFilePairs(ConfigFile& config) {
    // Move to the start of the block; the constructor has checked that it exists
    config.Rewind();
    config.Find("BeginFilePairs");

    // One file pair per line, until the end of the block
    for (std::string line = config.Next(); !Contains(line, "EndFilePairs"); line = config.Next()) {
        // Warn about a line that has no separator, but read it anyway
        if (!Contains(line, ";") && !Contains(line, "\t")) {
            LogError(ERR_FILE_IO, "Model::CTOR(): missing separator (;) in file pair.");
        }

        // Template file, then model input file. NextFileName() advances 'pos' past each name.
        std::size_t pos = 0;
        std::string templateName = NextFileName(line, pos);    // Template, with the parameter names in it
        std::string modelName = NextFileName(line, pos);       // Model input file written from the template

        // Push back into the vector of file pairs
        fileListPairs.push_back({ std::move(templateName), std::move(modelName) });
    }
}

/**************************************************************************************************************************************************************
ReadExtraFiles()

Reads the extra model files, which are copied to each worker directory (BeginExtraFiles ... EndExtraFiles, one file per line).
**************************************************************************************************************************************************************/
void Algorithm::ReadExtraFiles(ConfigFile& config) {
    // The block is optional; nothing to do without it
    config.Rewind();
    if (!config.Check("BeginExtraFiles")) {
        return;
    }

    // Make sure the end token exists, then return to the start of the block
    config.Find("EndExtraFiles");
    config.Rewind();
    config.Find("BeginExtraFiles");

    // One extra file per line
    for (std::string line = config.Next(); !Contains(line, "EndExtraFiles"); line = config.Next()) {
        // Read the (possibly space-containing) name from the start of the line
        std::size_t pos = 0;
        AddToCleanupList(NextFileName(line, pos));      // Copied to each worker directory
    }
}

/**************************************************************************************************************************************************************
ReadExtraDirectories()

Reads the extra model directories (BeginExtraDirs ... EndExtraDirs, one directory per line). Every file within each directory is added to the extra files, so
that it is copied to each worker directory. Directories are only copied when the model runs in a subdirectory.

Note: unlike the other blocks, the end of this block is only recognized by a line that is exactly "EndExtraDirs".
**************************************************************************************************************************************************************/
void Algorithm::ReadExtraDirectories(ConfigFile& config, UnmoveableString exeDirName) {
    // The block is optional; nothing to do without it
    config.Rewind();
    if (!config.Check("BeginExtraDirs")) {
        return;
    }

    // Make sure the end token exists, then return to the start of the block
    config.Find("EndExtraDirs");
    config.Rewind();
    config.Find("BeginExtraDirs");

    // One directory per line, until the end of the block
    for (std::string line = config.Next(); line != "EndExtraDirs"; line = config.Next()) {
        // Extra directory
        std::size_t pos = 0;
        const std::string extraDir = NextFileName(line, pos);

        // Copy the directory contents only when running in a model subdirectory. A '.' means the model runs in the current directory.
        if (exeDirName[0] == '.') {
            continue;                                   // The files are already where the model runs
        }

        // Construct the path to the source directory
        const std::filesystem::path currentPath = std::filesystem::current_path();
        const std::filesystem::path sourcePath = currentPath / extraDir;

        // Add every file within the directory (relative to the current directory) to the cleanup list. Subdirectories are searched as well.
        for (const auto& entry : std::filesystem::recursive_directory_iterator(sourcePath)) {
            if (!entry.is_directory()) {
                // The relative path recreates the directory structure in each worker directory
                AddToCleanupList(entry.path().lexically_relative(currentPath).string());
            }
        }
    }
}

/**************************************************************************************************************************************************************
ReadPreserveSetting()

Reads a model preservation setting (PreserveBestModel or PreserveModelOutput). The value is "yes", "no", or the path of a script that preserves the model;
the program stops if the script does not exist. The setting is left unchanged if the keyword is absent.

Note: the value is lowercased before it is used as the script path, as in the legacy code.
**************************************************************************************************************************************************************/
void Algorithm::ReadPreserveSetting(ConfigFile& config, std::string_view keyword, std::string_view description, bool& enabled,
                                    std::filesystem::path& command) {
    // Find the keyword; keep the current setting if it is absent
    config.Rewind();
    const std::optional<std::string> line = config.Check(std::string(keyword));
    if (!line) {
        return;
    }

    // Line format: '<keyword>   <value>'. The value is the second field.
    const std::string setting = ToLower(Field(*line, 1));

    if (setting == "yes") {
        // Preserve with the standard full archive of the worker directory
        enabled = true;

    } else if (setting == "no") {
        // Do not preserve
        enabled = false;

    } else {
        // Anything else is the path of a custom script, which must exist
        std::filesystem::path preserveInput = setting;
        if (!std::filesystem::exists(preserveInput)) {
            // Report the missing script on screen and in the error log, then stop
            const std::string message = "File for preserving " + std::string(description) + " (|" + setting + "|) not found";
            std::cout << message << std::endl;
            LogError(ERR_FILE_IO, message.c_str());
            ExitProgram(1);
        }

        // Preserve with the custom script
        enabled = true;
        command = preserveInput;
    }
}

/**************************************************************************************************************************************************************
ReadSolutionOptions()

Reads the optional settings that control how the model is solved and recorded. Settings marked "todo" are read but not yet used again, or are disabled.
**************************************************************************************************************************************************************/
void Algorithm::ReadSolutionOptions(ConfigFile& config) {

    // Each setting below rewinds first, because the settings may appear in any order in the input file

    // Diskless model (todo: reenable this functionality)
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("DisklessModel")) {
        if (IsYes(*line)) { m_bDiskless = true; }       // Read, but not yet used
    }

    // Solve on the primary worker as well as the secondary workers
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SolveOnPrimary")) {
        if (IsYes(*line)) { m_bSolveOnPrimary = true; } // Required when running a single process
    }

    // Preserve the model of each new best solution
    ReadPreserveSetting(config, "PreserveBestModel", "model best output", m_bPreserveModelBest, m_PreserveBestCmd);

    // Alternate objective function; the default is WSSE (todo: reenable the alternatives)
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("ObjectiveFunction")) {
        // Match on part of the name, without regard to case; the first match wins
        const std::string name = ToLower(Field(*line, 1));
        if (Contains(name, "user")) { m_ObjFuncId = OBJ_FUNC_USER; }
        else if (Contains(name, "sawe")) { m_ObjFuncId = OBJ_FUNC_SAWE; }
        else if (Contains(name, "wsse")) { m_ObjFuncId = OBJ_FUNC_WSSE; }
        else if (Contains(name, "pato")) { m_ObjFuncId = OBJ_FUNC_PATO; }
        else if (Contains(name, "gcop")) { m_ObjFuncId = OBJ_FUNC_GCOP; }
    }

    // Check sensitivities (todo: reenable this functionality)
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("CheckSensitivities")) {
        if (IsYes(*line)) { m_bCheckGlobalSens = true; }
    }*/

    // Use surrogate models (todo: reenable this functionality)
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("SurrogateApproach")) {
        if (IsYes(*line)) { m_bUseSurrogates = true; }
    }*/

    // Use SuperMUSE (todo: reenable this functionality; InitSuperMUSE() still reads the input file through a FILE*)
    /*bool bSMUSE = false;
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SuperMUSE")) {
        if (IsYes(*line)) {
            EnableSuperMUSE();
            InitSuperMUSE(pInFile, (ModelABC*)this);
            bSMUSE = true;
        }
    }*/

    // Preserve the output of every model solve
    ReadPreserveSetting(config, "PreserveModelOutput", "model output", m_bPreserveModelOutput, m_PreserveOutputCmd);

    // Warm start: resume a previously aborted or interrupted run whose output files were kept (TODO: rework this process)
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("WarmStart")) {
        if (IsYes(*line)) {
            // Let the user know the previous run will be resumed
            std::cout << "Warm Start has been activated" << std::endl;
            std::cout << "Ostrich will resume a pervious search" << std::endl;

            // Each algorithm checks this flag and restores its own state
            m_bWarmStart = true;
        }
    }

    // Caching: search the previously solved alternatives before solving the model, and reuse the objective of a match
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("Caching")) {
        if (IsYes(*line)) {
            // The cache is filled as alternatives are solved (see FindInCache())
            m_bCaching = true;
        }
    }

    // Number of digits of precision used when writing values
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("NumDigitsOfPrecision")) {
        // Parse the leading integer of the second field (an optional '+' sign is allowed)
        const std::string value = Field(*line, 1);
        const char* first = value.data();                   // Start of the value
        const char* last = value.data() + value.size();     // One past the end of the value
        if (first != last && *first == '+') { first++; }    // from_chars() does not accept a leading '+'

        // Keep the current setting if the value is not a number
        int precision = 0;
        if (std::from_chars(first, last, precision).ec == std::errc()) {
            m_Precision = precision;                        // Trailing characters after the number are ignored
        }

        // Check that the precision is in range
        if ((m_Precision < 1) || (m_Precision > 32)) {
            // Out of range: warn and fall back to the default
            LogError(ERR_FILE_IO, "Invalid precision setting - defaulting to 6 digits.");
            m_Precision = 6;
        }
    }

    // Telescoping strategy (todo: reenable this functionality)
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("TelescopingStrategy")) {
        const std::string tscp = ToLower(Field(*line, 1));
        if (tscp == "convex-power") m_Telescope = TSCOPE_PVEX;
        if (tscp == "convex") m_Telescope = TSCOPE_CVEX;
        if (tscp == "linear") m_Telescope = TSCOPE_LINR;
        if (tscp == "concave") m_Telescope = TSCOPE_CAVE;
        if (tscp == "delayed-concave") m_Telescope = TSCOPE_DCVE;
    }*/
}

/**************************************************************************************************************************************************************
CreateModelComponents()

Creates the parameter group, the observation group (for the WSSE and SAWE objective functions) and the objective function.
**************************************************************************************************************************************************************/
void Algorithm::CreateModelComponents() {

    // BoxCox transformation of the WSSE (todo: reenable reading BoxCoxTransformation)
    bool bBoxCox = false;                               // No transformation
    double boxCoxValue = 1.00;                          // Lambda of 1 leaves the residuals unchanged
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("BoxCoxTransformation")) {
        const std::string boxcox = ToLower(Field(*line, 1));
        if (boxcox == "extract") {
            boxCoxValue = ExtractBoxCoxValue();
        }
        else {
            boxCoxValue = std::stod(boxcox);
        }
        bBoxCox = true;
    }

    if (bSMUSE) CleanSuperMUSE();*/

    // Parameter group, with its bounds checked. NEW_PRINT records each allocation for the memory report.
    NEW_PRINT("ParameterGroup", 1);
    m_pParamGroup = new ParameterGroup(true);           // Reads the parameter blocks of the input file
    m_pParamGroup->CheckBounds();                       // Stops the program if an upper bound is below its lower bound

    // Observation group, needed by the objective functions that compare observations
    if ((m_ObjFuncId == OBJ_FUNC_WSSE) || (m_ObjFuncId == OBJ_FUNC_SAWE)) {
        NEW_PRINT("ObservationGroup", 1);
        m_pObsGroup = new ObservationGroup();           // Reads the observation block of the input file
    }

    // Objective function selected by ReadSolutionOptions()
    if (m_ObjFuncId == OBJ_FUNC_WSSE) {
        // Weighted sum of squared errors, optionally BoxCox transformed
        NEW_PRINT("WSSE", 1);
        m_pObjFunc = new WSSE(m_pObsGroup, bBoxCox, boxCoxValue);
    }
    else if (m_ObjFuncId == OBJ_FUNC_SAWE) {
        // Sum of absolute weighted errors
        NEW_PRINT("SAWE", 1);
        m_pObjFunc = new SAWE(m_pObsGroup);
    }
    else if (m_ObjFuncId == OBJ_FUNC_PATO) {
        // Pump-and-treat optimization objective computed from the parameters
        NEW_PRINT("PATO", 1);
        m_pObjFunc = new PATO(m_pParamGroup);
    }
    else if (m_ObjFuncId == OBJ_FUNC_GCOP) {
        // General constrained optimization problem objective computed from the parameters
        NEW_PRINT("GCOP", 1);
        m_pObjFunc = new GCOP(m_pParamGroup);
    }
    else { /* OBJ_FUNC_USER */
        // User-defined objective, read from the model output
        NEW_PRINT("USER", 1);
        m_pObjFunc = new UserObjFunc(GetOstExeOut());
    }

    // Flag objective functions that return more than one objective. A null array asks only for the count.
    if (m_pObjFunc->CalcMultiObjFunc(nullptr, -1) > 1) {
        m_bMultiObjProblem = true;
    }
}

/**************************************************************************************************************************************************************
AddToCleanupList()

Adds a file to the list of extra files that are copied to (and later cleaned from) the model subdirectory.
**************************************************************************************************************************************************************/
void Algorithm::AddToCleanupList(const std::string& fileName) {
    if (m_pFileCleanupList == nullptr) {
        // First entry creates the list
        m_pFileCleanupList = new FileList(fileName.c_str());
    }
    else {
        // Later entries are appended
        m_pFileCleanupList->Insert(fileName.c_str());
    }
}


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

2. MODEL COMPONENTS AND THE OBJECTIVE FUNCTION

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
GetObsGroupPtr()

Returns the observation group. It is null for objective functions that do not compare observations (PATO, GCOP and user-defined).
**************************************************************************************************************************************************************/
ObservationGroup* Algorithm::GetObsGroupPtr() {
    // Owned by the algorithm; callers must not delete it
    return m_pObsGroup;
}

/**************************************************************************************************************************************************************
GetNumObservations()

Returns the number of observations, or 0 if no observation group exists (e.g. user-defined objective functions)
**************************************************************************************************************************************************************/
int Algorithm::GetNumObservations() {
    return (m_pObsGroup != nullptr) ? m_pObsGroup->GetNumObs() : 0;
}

/**************************************************************************************************************************************************************
GetParamGroupPtr()

Returns the parameter group.
**************************************************************************************************************************************************************/
ParameterGroup* Algorithm::GetParamGroupPtr() {
    // Owned by the algorithm; callers must not delete it
    return m_pParamGroup;
}

/**************************************************************************************************************************************************************
GetObjFuncPtr()

Returns the objective function.
**************************************************************************************************************************************************************/
ObjectiveFunction* Algorithm::GetObjFuncPtr() {
    // Owned by the algorithm; callers must not delete it
    return m_pObjFunc;
}

/**************************************************************************************************************************************************************
PerformParameterCorrections()

Applies the parameter corrections, if any are defined.
**************************************************************************************************************************************************************/
void Algorithm::PerformParameterCorrections() {
    // Null unless the input file defines parameter corrections
    if (m_pParameterCorrection != nullptr) { m_pParameterCorrection->Execute(); }
}

/**************************************************************************************************************************************************************
GetObjectiveFunctionString()

Returns the string describing the objective function type.
**************************************************************************************************************************************************************/
UnchangeableString Algorithm::GetObjectiveFunctionString() {
    // The objective function knows its own name, such as "WSSE"
    return m_pObjFunc->GetObjFuncStr();
}

/**************************************************************************************************************************************************************
GetBestSingleObjective()

Finds the lowest objective of a set of alternatives and its index. The first of several equal lowest objectives is the best.
**************************************************************************************************************************************************************/
void Algorithm::GetBestSingleObjective(const std::vector<double>& objectives, double& bestObjective, int& bestIndex) {

    // The first entry with the lowest objective is the best
    const auto best = std::ranges::min_element(objectives);

    // Convert the iterator to an index into the alternatives
    bestIndex = static_cast<int>(std::distance(objectives.begin(), best));

    // Return the objective itself
    bestObjective = *best;
}

/**************************************************************************************************************************************************************
CalculateConvergence()

Measures how close a population is to the best objective, in the same way for every algorithm. The result is the relative difference between the median
objective of the population and the best objective; the algorithm compares it with its convergence tolerance.
**************************************************************************************************************************************************************/
double Algorithm::CalculateConvergence(double median) {
    // Define an initial placeholder value for the convergence
    double convergence = INFINITY;

    // Handle the convergence calculation based on the magnitude of the median
    if (median != 0) {
        // The median is nonzero, which means the normal process should be followed
        convergence = fabs((median - m_BestObjective) / median);    // Relative distance of the median from the best

    } else if (median == 0 && m_BestObjective != 0) {
        // This is an infeasible condition since it will result in a divide by zero error. However, the solve is still ongoing and may not be converged yet.

        // The check that needs to be made is if the best objective is within the tolerance of the algorithm. If it is, then the solve should be considered
        // converged. If it's not, then the solve should continue. In either case, this keys off the absolute value of the best objective, which is what
        // should be returned here for that later check.
        convergence = fabs(m_BestObjective);

    } else if (median == 0 && m_BestObjective == 0) {
        // This is a degenerate case where the solve should be considered converged. Set the convergenced value to zero.
        convergence = 0;
    }

    // Return the convergence value to the algorithm implmentation
    return convergence;
}


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

3. WORKER SETUP AND SHUTDOWN

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
SetMultiObjective()

Configures a multi-objective solution, in which each solve returns one objective per observation group (WSSE). This must be called before ConfigureWorkers().
Preserving the best model is not available for multi-objective solutions and is disabled.
**************************************************************************************************************************************************************/
void Algorithm::SetMultiObjective(int numberOfObjectives) {

    // Each solve returns at least one objective
    m_ObjectiveType = multi;                                // Sent to each worker by ConfigureObjectiveType()
    m_NumObjectives = (std::max)(numberOfObjectives, 1);   // parentheses guard against the Windows max() macro

    // Preserving the best model compares single objectives, so it can't be used
    if (m_bPreserveModelBest) {
        // Turn it off and tell the user, in the error log and on screen
        m_bPreserveModelBest = false;
        LogError(ERR_FILE_IO, "PreserveBestModel is not available for multi-objective algorithms and has been disabled.");
        std::cout << "PreserveBestModel is not available for multi-objective algorithms and has been disabled." << std::endl;
    }
}

/**************************************************************************************************************************************************************
SetResidualObjectives()

Configures a solution in which each solve returns one objective per observation: its weighted residual, weight x (measured - simulated). Used by regression
statistics, which needs the change in every observation to build the Jacobian. The solves are managed by ManageMultiObjectiveIterations(). This must be
called before ConfigureWorkers().

Preserving the best model compares single objectives, so it is not available for these solutions and is disabled.
**************************************************************************************************************************************************************/
void Algorithm::SetResidualObjectives() {

    // One residual per observation
    m_ObjectiveType = residuals;                            // Sent to each worker by ConfigureObjectiveType()
    m_NumObjectives = (std::max)(m_pObsGroup->GetNumObs(), 1);   // parentheses guard against the Windows max() macro

    // Preserving the best model compares single objectives, so it can't be used
    if (m_bPreserveModelBest) {
        // Turn it off and tell the user, in the error log and on screen
        m_bPreserveModelBest = false;
        LogError(ERR_FILE_IO, "PreserveBestModel is not available for regression statistics and has been disabled.");
        std::cout << "PreserveBestModel is not available for regression statistics and has been disabled." << std::endl;
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkers()

Sends the model setup to every secondary worker, then sets up the primary worker if SolveOnPrimary is enabled. solveCounts holds the number of solves each
worker (by rank) has already made; it is nonzero only when warm starting (see RestorePreviousSolves()).
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkers(const std::vector<int>& solveCounts) {

    // Send the setup to each secondary worker over MPI. Rank 0 is the primary worker, so the secondary workers start at rank 1.
    for (int entryWorker = 1; entryWorker < NumberOfProcesses(); entryWorker++) {
        ConfigureWorker(entryWorker, true, solveCounts[entryWorker]);   // Each worker waits in ModelWorker::SetupMPI() for this
    }

    // Set up the primary worker if it also solves the model
    if (m_bSolveOnPrimary) {
        // Construct a local model worker
        m_primaryWorker = ModelWorker(false);

        // Set the model setup directly into it
        ConfigureWorker(0, false, solveCounts[0]);

        // Create the worker directory and prepare it for solving
        m_primaryWorker.SetupWorker();
    }
}

/**************************************************************************************************************************************************************
TerminateWorkers()

Tells every secondary worker that the analysis is over. Each worker answers with a final ready signal, which is only received by ReceiveFinalReadySignals().
**************************************************************************************************************************************************************/
void Algorithm::TerminateWorkers() {

    // Rank 0 is the primary worker; it has nothing to terminate
    for (int entryWorker = 1; entryWorker < NumberOfProcesses(); entryWorker++) {
        // A continue value of 0 ends the worker's solve loop
        SendWorkerContinue(entryWorker, false);
    }
}

/**************************************************************************************************************************************************************
ReceiveFinalReadySignals()

Receives the ready signal that each secondary worker sends after it is told to terminate. TerminateWorkers() does not receive these signals, which is fine
when the analysis ends, but leaves one waiting from every worker. If the workers are configured again for another phase of the analysis (such as the
Levenberg-Marquardt phase of the PSO-GML hybrid), call this after TerminateWorkers() so that a stale signal is not mistaken for a worker that is ready for work.
**************************************************************************************************************************************************************/
void Algorithm::ReceiveFinalReadySignals() {

    // Receive and discard the final ready signal of each secondary worker. Rank 0 is the primary worker and sends no signal.
    for (int entryWorker = 1; entryWorker < NumberOfProcesses(); entryWorker++) {
        // The value of the signal is not used
        int workerValue;

        // Wait for the signal from this specific worker
        MPI_Recv(&workerValue, 1, MPI_INT, entryWorker, tag_continue, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }
}

/**************************************************************************************************************************************************************
BroadcastToWorkers()

Shares a yes/no decision of the primary worker with every secondary worker. This is the primary side of a broadcast: each secondary worker must call
ModelWorker::ReceiveBroadcastFromPrimary() at the same point in its work, or the workers will wait indefinitely.

Used by the PSO-GML hybrid so that the secondary workers know if a warm start skips the particle swarm phase.
**************************************************************************************************************************************************************/
void Algorithm::BroadcastToWorkers(bool value) {

    // MPI has no bool type, so send the decision as an int
    int flag = value ? 1 : 0;

    // Send the decision from the primary worker (rank 0) to every secondary worker
    MPI_Bcast(&flag, 1, MPI_INT, 0, MPI_COMM_WORLD);
}


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

4. WORKER CONFIGURATION

Each function sends one part of the model setup to a secondary worker over MPI (bMPI true), or sets it directly into the primary worker (bMPI false). The
order of the MPI messages must match the order in which ModelWorker::SetupMPI() receives them.

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
ConfigureWorker()

Sends the full model setup to one worker, in the order the worker expects it. solves is the number of solves the worker has already made.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorker(int workerRank, bool bMPI, int solves) {
    ConfigureWorkerDirectory(workerRank, bMPI);                 // Where the worker runs the model
    ConfigureWorkerSolveCommand(workerRank, bMPI);              // How the worker runs the model
    ConfigureWorkerArchiveCommand(workerRank, bMPI);            // How the worker preserves the model
    ConfigureWorkerExtraFiles(workerRank, bMPI);                // Extra files copied to the worker directory
    ConfigureWorkerFilePairs(workerRank, bMPI);                 // Template files and the model files they create
    ConfigureWorkerObservations(workerRank, bMPI);              // Observations compared with the model output
    ConfigureWorkerParameterGroups(workerRank, bMPI);           // Parameters written into the templates
    ConfigureSolveCounts(workerRank, bMPI, solves);             // Number of solves already made
    ConfigureObjectiveType(workerRank, bMPI);                   // What each solve returns
}

/**************************************************************************************************************************************************************
ConfigureWorkerDirectory()

Sends the stem of the worker directory. The worker appends its rank to it.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerDirectory(int workerRank, bool bMPI) {
    if (bMPI) {
        // Send to the secondary worker
        SendString(m_DirPrefix, workerRank, tag_directory);
    } else {
        // Set into the primary worker
        m_primaryWorker.SetWorkerDirectory(m_DirPrefix);
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkerSolveCommand()

Sends the command that solves the model.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerSolveCommand(int workerRank, bool bMPI) {
    if (bMPI) {
        // Send to the secondary worker
        SendString(m_ExecCmd, workerRank, tag_solve);
    } else {
        // Set into the primary worker
        m_primaryWorker.SetWorkerSolveCommand(m_ExecCmd);
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkerArchiveCommand()

Sends the two model preservation options: preserving the output of every solve, then preserving the model of the best solution. Each is sent as the code
from PreserveMode(), followed by the custom script if one is used.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerArchiveCommand(int workerRank, bool bMPI) {

    // Custom scripts, if any. An empty string means no script was given.
    const std::string outputCommand = m_PreserveOutputCmd.string();     // Run after every solve
    const std::string bestCommand = m_PreserveBestCmd.string();         // Run after each new best solve

    // How each option is preserved: not at all, by a full archive, or by the custom script
    const int outputMode = PreserveMode(m_bPreserveModelOutput, outputCommand);
    const int bestMode = PreserveMode(m_bPreserveModelBest, bestCommand);

    if (bMPI) {
        // Send to the secondary worker, output option first
        SendPreserveMode(workerRank, outputMode, outputCommand);
        SendPreserveMode(workerRank, bestMode, bestCommand);

    } else {
        // Set into the primary worker, output option first
        m_primaryWorker.SetWorkerPreserveArchiveCommand(outputMode, outputCommand);
        m_primaryWorker.SetWorkerPreserveBestCommand(bestMode, bestCommand);
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkerExtraFiles()

Sends the names of the extra files copied to the worker directory: the number of files, then each name.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerExtraFiles(int workerRank, bool bMPI) {

    // Collect the file names from the cleanup list
    std::vector<std::string> files;
    for (FileList* pCur = m_pFileCleanupList; pCur != nullptr; pCur = pCur->GetNext()) {
        // Walk the linked list; it is null when there are no extra files
        files.emplace_back(pCur->GetName());
    }

    if (bMPI) {
        // Send the number of extra files, then each file name
        SendInteger(static_cast<int>(files.size()), workerRank, tag_textLength);
        for (const std::string& fileName : files) {
            SendString(fileName, workerRank, tag_textFile);
        }

    } else {
        // Set into the primary worker
        m_primaryWorker.SetWorkerExtraFiles(files);
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkerFilePairs()

Sends the file pairs: the number of pairs, then the template and model file names of each pair.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerFilePairs(int workerRank, bool bMPI) {

    if (bMPI) {
        // Send the number of file pairs
        SendInteger(static_cast<int>(fileListPairs.size()), workerRank, tag_fileLength);

        // Send each template and destination name
        for (const std::vector<std::string>& filePair : fileListPairs) {
            SendString(filePair[0], workerRank, tag_filePairs);         // Template file
            SendString(filePair[1], workerRank, tag_filePairs);         // Model input file
        }

    } else {
        // Set into the primary worker
        m_primaryWorker.SetWorkerFilePairs(fileListPairs);
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkerObservations()

Sends the observations: the number of observations and groups, then the components of each observation. The primary worker shares the observation group.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerObservations(int workerRank, bool bMPI) {

    // The primary worker uses the observation group directly
    if (!bMPI) {
        m_primaryWorker.SetWorkerObservations(m_pObsGroup);
        return;
    }

    // Send the number of observations and groups
    const int numberOfObservations = m_pObsGroup->GetNumObs();
    SendInteger(numberOfObservations, workerRank, tag_obsLengthNum);            // Sizes the worker's observation arrays
    SendInteger(m_pObsGroup->GetNumGroups(), workerRank, tag_obsLengthGroup);   // Number of observation groups, used to build the worker's ObservationGroup

    // Send each observation
    for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
        Observation* obs = m_pObsGroup->GetObsPtr(entryObservation);

        // Values that are not sent as strings or integers
        double obsValue = obs->GetMeasuredValueUntransformed();
        double obsWeight = obs->GetWeightFactor();
        char obsToken = obs->GetToken();

        // Send each component, in the order the worker receives them
        SendString(obs->GetName(), workerRank, tag_obsName);                                // Observation name
        MPI_Send(&obsValue, 1, MPI_DOUBLE, workerRank, tag_obsValue, MPI_COMM_WORLD);       // Measured value
        MPI_Send(&obsWeight, 1, MPI_DOUBLE, workerRank, tag_obsWeight, MPI_COMM_WORLD);     // Weight

        // Where the simulated value is found in the model output
        SendString(obs->GetFileName(), workerRank, tag_obsFile);                            // Output file
        SendString(obs->GetKeyword(), workerRank, tag_obsKeyword);                          // Keyword to search for
        SendInteger(obs->GetLine(), workerRank, tag_obsLine);                               // Line offset from the keyword
        SendInteger(obs->GetColumn(), workerRank, tag_obsColumn);                           // Column on that line
        MPI_Send(&obsToken, 1, MPI_CHAR, workerRank, tag_obsToken, MPI_COMM_WORLD);         // Column separator

        // How the observation is used in the objective
        SendInteger(obs->IsAugmented() ? 1 : 0, workerRank, tag_obsAugmented);              // Augmented (MPI has no bool type)
        SendString(obs->GetGroup(), workerRank, tag_obsGroup);                              // Observation group
    }
}

/**************************************************************************************************************************************************************
ConfigureWorkerParameterGroups()

Sends the parameters: the total number, then the real, integer and tied parameters in turn (each as a count followed by every parameter). Tied parameters
appear to the worker as more real parameters. The primary worker shares the parameter group.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerParameterGroups(int workerRank, bool bMPI) {

    // The primary worker uses the parameter group directly
    if (!bMPI) {
        m_primaryWorker.SetWorkerParameters(m_pParamGroup);
        return;
    }

    // Total number of parameters, including tied parameters
    SendInteger(m_pParamGroup->GetNumParams() + m_pParamGroup->GetNumTiedParams(), workerRank, tag_paramTotalNum);

    // Real parameters: name, initial value (untransformed) and fixed format
    const int numberOfRealParameters = m_pParamGroup->GetNumRealParams();
    SendInteger(numberOfRealParameters, workerRank, tag_paramTotalReal);

    for (int entryParameter = 0; entryParameter < numberOfRealParameters; entryParameter++) {
        // Real parameters come first in the parameter group
        RealParam* param = static_cast<RealParam*>(m_pParamGroup->GetParamPtr(entryParameter));

        // The worker writes model values, so undo any transformation (such as log10)
        double sampleValue = param->ConvertOutVal(param->GetEstimatedValueTransformed());

        // Send the components, in the order the worker receives them
        SendString(param->GetName(), workerRank, tag_paramRealName);                        // Name, as it appears in the templates
        MPI_Send(&sampleValue, 1, MPI_DOUBLE, workerRank, tag_paramRealInit, MPI_COMM_WORLD);
        SendString(param->GetFixFmt(), workerRank, tag_paramRealFmt);                       // Fixed format used to write the value
    }

    // Integer parameters: name and initial value. They follow the real parameters in the parameter group.
    const int numberOfIntegerParameters = m_pParamGroup->GetNumIntParams();
    SendInteger(numberOfIntegerParameters, workerRank, tag_paramTotalInt);

    for (int entryParameter = numberOfRealParameters; entryParameter < numberOfRealParameters + numberOfIntegerParameters; entryParameter++) {
        IntParam* param = static_cast<IntParam*>(m_pParamGroup->GetParamPtr(entryParameter));

        // Integer parameters are never transformed, so the stored value is the model value
        SendString(param->GetName(), workerRank, tag_paramInitName);
        SendInteger(static_cast<int>(param->GetEstimatedValueTransformed()), workerRank, tag_paramIntInit);
    }

    // Tied parameters, sent like real parameters
    const int numberOfTiedParameters = m_pParamGroup->GetNumTiedParams();
    SendInteger(numberOfTiedParameters, workerRank, tag_paramTotalReal);

    for (int entryParameter = 0; entryParameter < numberOfTiedParameters; entryParameter++) {
        // Tied parameters are stored separately from the adjustable parameters
        TiedParamABC* param = m_pParamGroup->GetTiedParamPtr(entryParameter);
        double sampleValue = param->GetEstimatedValueTransformed();                         // Computed from the parameters it is tied to

        // Send with the real parameter tags, so the worker treats it as one more real parameter
        SendString(param->GetName(), workerRank, tag_paramRealName);
        MPI_Send(&sampleValue, 1, MPI_DOUBLE, workerRank, tag_paramRealInit, MPI_COMM_WORLD);
        SendString(param->GetFixFmt(), workerRank, tag_paramRealFmt);
    }

    // Geometry parameters would also be sent like real parameters (todo: reenable once the worker supports them)
    /*int numberOfGeomParameters = m_pParamGroup->m_NumGeom;
    MPI_Send(&numberOfGeomParameters, 1, MPI_INT, workerRank, tag_paramTotalReal, MPI_COMM_WORLD);

    for (int entryParameter = 0; entryParameter < numberOfGeomParameters; entryParameter++) {
        GeomParamABC* param = m_pParamGroup->GetGeomParamPtr(entryParameter);
        double sampleValue = param->GetEstimatedValueTransformed();

        SendString(param->GetName(), workerRank, tag_paramRealName);
        MPI_Send(&sampleValue, 1, MPI_DOUBLE, workerRank, tag_paramRealInit, MPI_COMM_WORLD);
        SendString(param->GetFixFmt(), workerRank, tag_paramRealFmt);
    }*/
}

/**************************************************************************************************************************************************************
ConfigureSolveCounts()

Sends the number of solves the worker has already made, so that its run numbering continues after a warm start.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureSolveCounts(int workerRank, bool bMPI, int solves) {
    if (bMPI) {
        // Send to the secondary worker
        SendInteger(solves, workerRank, tag_counts);
    } else {
        // Set into the primary worker
        m_primaryWorker.SetSolveCounter(solves);
    }
}

/**************************************************************************************************************************************************************
ConfigureObjectiveType()

Sends what each solve returns: the objective type (single, multi or residuals), then the number of objectives.
**************************************************************************************************************************************************************/
void Algorithm::ConfigureObjectiveType(int workerRank, bool bMPI) {
    if (bMPI) {
        // Send to the secondary worker, type first; both share a tag, so the order matters
        SendInteger(m_ObjectiveType, workerRank, tag_objective);
        SendInteger(m_NumObjectives, workerRank, tag_objective);
    } else {
        // Set into the primary worker
        m_primaryWorker.SetObjectiveType(m_ObjectiveType, m_NumObjectives);
    }
}


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

5. SOLVING ALTERNATIVES

The conversation with a secondary worker, for each alternative it solves:
    worker  -> primary   ready signal (tag_continue)
    primary -> worker    continue = 1 (tag_continue), then the alternative index and parameter values (tag_data)
    worker  -> primary   the alternative index, then its objectives (tag_data)
    primary -> worker    preserve the model as the best? (tag_preserveBest; single objective with PreserveBestModel only)
    worker  -> primary   preserve finished (tag_preserveBest; only if it was asked to preserve)

When the analysis is over, the primary answers a ready signal with continue = 0 (see TerminateWorkers()).

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
ManageSingleObjectiveIterations()

Solves parameters[startingIndex] onward and stores the objective of each alternative in returnArray, at the same index. An empty alternative is not solved
and receives an infinite objective, as does an alternative whose solve fails. If caching is enabled, alternatives already in the cache take their cached
objective and are not solved again. numberOfParameters is not used.

If PreserveBestModel is enabled, the model of each solve that improves on the best objective is preserved.
**************************************************************************************************************************************************************/
void Algorithm::ManageSingleObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex, [[maybe_unused]] int numberOfParameters,
                                                std::vector<double>& returnArray) {

    // Best objective so far in this set of solves, used to decide when to preserve the best model
    double bestObjectiveIteration = m_BestObjective;

    // Decide which alternatives need solving
    std::vector<int> indicesToSolve;
    for (int entryAlternative = startingIndex; entryAlternative < std::ssize(parameters); entryAlternative++) {

        if (parameters[entryAlternative].empty()) {
            // The alternative has been flagged as invalid for this analysis, typically for vector alignment. It is not solved.
            returnArray[entryAlternative] = kInfinity;

        } else if (const std::optional<std::size_t> cachePosition = FindInCache(parameters[entryAlternative])) {
            // Already solved: take the cached objective
            m_NumCacheHits++;
            returnArray[entryAlternative] = m_CacheObjectives[*cachePosition];

        } else {
            // Not solved yet
            indicesToSolve.push_back(entryAlternative);
        }
    }

    // A result from a secondary worker: the alternative index, then its objective. DispatchAlternatives() calls this for each result.
    const WorkerResultHandler storeWorkerResult = [&](const std::vector<double>& message, const MPI_Status& status) {
        // Unpack the message; the index travels as a double
        const int alternativeIndex = static_cast<int>(message[0]);
        const double objective = message[1];

        // Store the objective and add it to the cache
        returnArray[alternativeIndex] = objective;
        CacheSingleObjectiveResult(parameters[alternativeIndex], objective);

        // Answer the worker's preserve-best question. The status identifies which worker sent the result.
        ManagePreserveBest(bestObjectiveIteration, objective, status);
    };

    // A solve on the primary worker. DispatchAlternatives() calls this when SolveOnPrimary is enabled.
    const PrimarySolveHandler solveOnPrimary = [&](int alternativeIndex) {
        // Set the parameters, including the tied parameters, into the primary worker
        m_primaryWorker.SetStandardParameters(AddTiedParametersToAlternative(parameters[alternativeIndex]));

        try {
            // Solve the model. This throws if the model fails or its output can't be read.
            const double objective = m_primaryWorker.StdExecute(0);

            // Store the objective and add it to the cache
            returnArray[alternativeIndex] = objective;
            CacheSingleObjectiveResult(parameters[alternativeIndex], objective);

            // Preserve the model if it is the new best. No MPI is needed; the primary worker preserves its own directory.
            if (m_bPreserveModelBest && objective < bestObjectiveIteration) {
                bestObjectiveIteration = objective;                     // Later solves must beat this one
                m_primaryWorker.PreserveBestModel(true);
            }

            // Preserve the output of every solve, if enabled
            if (m_bPreserveModelOutput) {
                m_primaryWorker.PreserveArchiveModel();
            }

        } catch (...) {
            // Solution failed. Fail by keeping the infinite value in the array
        }
    };

    // Solve the alternatives. Each message holds the alternative index and one objective.
    DispatchAlternatives(parameters, indicesToSolve, 2, storeWorkerResult, solveOnPrimary);
}

/**************************************************************************************************************************************************************
ManageMultiObjectiveIterations()

Solves parameters[startingIndex] onward when each solve returns several objectives. Each entry of objectives receives the vector of objectives of the
corresponding alternative: one per observation group after SetMultiObjective(), or one residual per observation after SetResidualObjectives(). One of these
must be called before the workers are configured.

An empty alternative is not solved and receives infinite objectives, as does an alternative whose solve fails. If caching is enabled, alternatives already in
the cache take their cached objectives and are not solved again.
**************************************************************************************************************************************************************/
void Algorithm::ManageMultiObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex,
                                               std::vector<std::vector<double>>& objectives) {

    // Objectives of an alternative that is not solved, or whose solve fails
    const std::vector<double> failed(m_NumObjectives, kInfinity);

    // Make sure the result vector is large enough
    if (objectives.size() < parameters.size()) {
        objectives.resize(parameters.size(), failed);
    }

    // Decide which alternatives need solving
    std::vector<int> indicesToSolve;
    for (int entryAlternative = startingIndex; entryAlternative < std::ssize(parameters); entryAlternative++) {

        if (parameters[entryAlternative].empty()) {
            // The alternative has been flagged as invalid for this analysis. It is not solved.
            objectives[entryAlternative] = failed;

        } else if (const std::optional<std::size_t> cachePosition = FindInCache(parameters[entryAlternative])) {
            // Already solved: take the cached objectives
            m_NumCacheHits++;
            objectives[entryAlternative] = m_CacheMultiObjectives[*cachePosition];

        } else {
            // Not solved yet
            indicesToSolve.push_back(entryAlternative);
        }
    }

    // A result from a secondary worker: the alternative index, then its objectives. DispatchAlternatives() calls this for each result.
    // The status is not needed, since preserving the best model is not available for these solutions.
    const WorkerResultHandler storeWorkerResult = [&](const std::vector<double>& message, const MPI_Status&) {
        // Split the message into the index (first value) and the objectives (the rest), then store them
        StoreMultiObjectiveResult(parameters, objectives, static_cast<int>(message[0]), std::vector<double>(message.begin() + 1, message.end()));
    };

    // A solve on the primary worker. DispatchAlternatives() calls this when SolveOnPrimary is enabled.
    const PrimarySolveHandler solveOnPrimary = [&](int alternativeIndex) {
        // Set the parameters, including the tied parameters, into the primary worker
        m_primaryWorker.SetStandardParameters(AddTiedParametersToAlternative(parameters[alternativeIndex]));

        try {
            // Solve the model, then store the objectives and add them to the cache. ExecuteMulti() throws if the solve fails.
            StoreMultiObjectiveResult(parameters, objectives, alternativeIndex, m_primaryWorker.ExecuteMulti());

            // Preserve the output of every solve, if enabled
            if (m_bPreserveModelOutput) {
                m_primaryWorker.PreserveArchiveModel();
            }

        } catch (...) {
            // Solution failed. Fail by keeping the infinite values in the array
        }
    };

    // Solve the alternatives. Each message holds the alternative index and every objective.
    DispatchAlternatives(parameters, indicesToSolve, m_NumObjectives + 1, storeWorkerResult, solveOnPrimary);
}

/**************************************************************************************************************************************************************
DispatchAlternatives()

Solves the alternatives parameters[indicesToSolve[...]], sharing them between the secondary workers and (if SolveOnPrimary is enabled) the primary worker.
Each pass of the loop:
1. Collects every result that has arrived, passing each to storeWorkerResult.
2. Sends the next alternatives to every secondary worker that is ready for work.
3. Solves the next alternative on the primary worker, if enabled, by calling solveOnPrimary.
Once every alternative has been handed out, it waits for the remaining results. Each result message holds messageSize values: the alternative index, then
the objectives. Every solve, successful or not, adds one to m_NumSolves.
**************************************************************************************************************************************************************/
void Algorithm::DispatchAlternatives(const std::vector<std::vector<double>>& parameters, const std::vector<int>& indicesToSolve, int messageSize,
                                     const WorkerResultHandler& storeWorkerResult, const PrimarySolveHandler& solveOnPrimary) {

    // MPI handles for checking and receiving messages
    MPI_Message mpiMessage;
    MPI_Status mpiStatus;
    int requestFlag = 1;                                // A result message is waiting
    int sendFlag = 1;                                   // A ready signal is waiting

    // Progress through the alternatives
    const int numberToSolve = static_cast<int>(indicesToSolve.size());
    int sendCounter = 0;                                // Alternatives handed out
    int receiveCounter = 0;                             // Results collected
    std::vector<double> message(messageSize);           // Buffer for one result message

    // Hand out every alternative
    while (sendCounter < numberToSolve) {

        // 1. Collect every result that has arrived
        while (requestFlag) {
            // Check, without waiting, for a result from any worker. The flag is cleared when none is waiting, which ends this loop.
            MPI_Improbe(MPI_ANY_SOURCE, tag_data, MPI_COMM_WORLD, &requestFlag, &mpiMessage, &mpiStatus);

            if (requestFlag) {
                try {
                    // Receive the alternative index and objectives, and store them
                    MPI_Mrecv(message.data(), messageSize, MPI_DOUBLE, &mpiMessage, &mpiStatus);
                    storeWorkerResult(message, mpiStatus);

                } catch (...) {
                    // Read from the secondary worker failed. Fail by keeping the infinite values in the array
                }

                // Count the result whether or not it was stored
                receiveCounter++;
                m_NumSolves++;
            }
        }

        // 2. Send the next alternatives to every worker that is ready
        while (sendFlag) {
            // Check, without waiting, for a ready signal from any worker. The flag is cleared when none is waiting, which ends this loop.
            MPI_Improbe(MPI_ANY_SOURCE, tag_continue, MPI_COMM_WORLD, &sendFlag, &mpiMessage, &mpiStatus);

            if (sendFlag) {
                // Receive the ready signal; its source is the worker that is ready
                int workerValue;
                MPI_Mrecv(&workerValue, 1, MPI_INT, &mpiMessage, &mpiStatus);

                // Send the next alternative to that worker
                SendAlternativeToWorker(mpiStatus.MPI_SOURCE, indicesToSolve[sendCounter], parameters[indicesToSolve[sendCounter]]);
                sendCounter++;

                // Stop sending once every alternative has been handed out. Any other ready workers wait for the next set of alternatives.
                if (sendCounter == numberToSolve) {
                    break;
                }
            }
        }

        // 3. Solve the next alternative on the primary worker, if enabled. The workers keep solving while the primary does.
        if (m_bSolveOnPrimary && sendCounter < numberToSolve) {
            solveOnPrimary(indicesToSolve[sendCounter]);           // Blocks until the primary's solve finishes

            // The primary solve is handed out and collected at once
            sendCounter++;
            receiveCounter++;
            m_NumSolves++;
        }

        // Check for messages again on the next pass
        requestFlag = 1;                                // Results
        sendFlag = 1;                                   // Ready signals
    }

    // Every alternative has been handed out. Wait for the remaining results.
    while (receiveCounter < numberToSolve) {
        // Check, without waiting, for a result from any worker. This loop repeats until every result is in.
        MPI_Improbe(MPI_ANY_SOURCE, tag_data, MPI_COMM_WORLD, &requestFlag, &mpiMessage, &mpiStatus);

        if (requestFlag) {
            // Receive the alternative index and objectives, and store them. Unlike above, a failure here is not caught.
            MPI_Mrecv(message.data(), messageSize, MPI_DOUBLE, &mpiMessage, &mpiStatus);
            storeWorkerResult(message, mpiStatus);

            // Count the result
            receiveCounter++;
            m_NumSolves++;
        }
    }
}

/**************************************************************************************************************************************************************
SendAlternativeToWorker()

Hands one alternative to a secondary worker that is ready for work: tells it to continue, then sends the alternative index and its parameter values.
**************************************************************************************************************************************************************/
void Algorithm::SendAlternativeToWorker(int workerRank, int alternativeIndex, const std::vector<double>& alternative) {

    // Tell the worker to continue
    SendWorkerContinue(workerRank, true);

    // Send the parameters, including the tied parameters
    SendWorkerParameters(workerRank, alternativeIndex, AddTiedParametersToAlternative(alternative));
}

/**************************************************************************************************************************************************************
AddTiedParametersToAlternative()

Sets the alternative into the parameter group and returns it with the resulting tied parameter values appended. Integer parameters are replaced with the
rounded, clamped values stored by the parameter group, so the model receives exactly what OSTRICH records.
**************************************************************************************************************************************************************/
std::vector<double> Algorithm::AddTiedParametersToAlternative(const std::vector<double>& parameters) {

    // Copy the alternative so integer parameters can be replaced with their rounded values
    std::vector<double> parametersWithTied = parameters;

    // Set the alternative values into the parameter group
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        // Setting the value rounds and clamps integer parameters, and updates any tied parameters
        ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParameter);
        temp->SetEstimatedValueTransformed(parameters[entryParameter]);

        // Integer parameters follow the real parameters. Use the value stored by the parameter.
        if (entryParameter >= m_pParamGroup->GetNumRealParams()) {
            parametersWithTied[entryParameter] = temp->GetEstimatedValueTransformed();
        }
    }

    // Append the tied parameter values, which the parameter group has updated from the values above
    for (int entryParameterTied = 0; entryParameterTied < m_pParamGroup->GetNumTiedParams(); entryParameterTied++) {
        parametersWithTied.push_back(m_pParamGroup->GetTiedParamPtr(entryParameterTied)->GetEstimatedValueTransformed());
    }

    // Adjustable parameters first, then the tied parameters
    return parametersWithTied;
}

/**************************************************************************************************************************************************************
SendWorkerContinue()

Tells a secondary worker to continue with another solve (true) or to stop (false).
**************************************************************************************************************************************************************/
void Algorithm::SendWorkerContinue(int workerRank, bool workerContinue) {
    // MPI has no bool type, so send the decision as an int
    int transferValue = workerContinue ? 1 : 0;

    // Synchronous send: returns only once the worker has started receiving it
    MPI_Ssend(&transferValue, 1, MPI_INT, workerRank, tag_continue, MPI_COMM_WORLD);
}

/**************************************************************************************************************************************************************
SendWorkerParameters()

Sends an alternative to a secondary worker as one message: the alternative index, then the untransformed value of each adjustable parameter, then the value
of each tied parameter. The values are also set into the parameter group, which updates the tied parameters.

Only the first GetNumParams() values of parametersRegular are used; the tied parameter values are taken from the parameter group.
**************************************************************************************************************************************************************/
void Algorithm::SendWorkerParameters(int workerRank, int alternativeIndex, const std::vector<double>& parametersRegular) {

    // The message starts with the alternative index
    std::vector<double> parametersTemp;
    parametersTemp.push_back(static_cast<double>(alternativeIndex));

    // Adjustable parameters, converted from transformed to model values
    for (int entryParameter = 0; entryParameter < m_pParamGroup->m_NumParams; entryParameter++) {
        ParameterABC* param = m_pParamGroup->GetParamPtr(entryParameter);

        // Update the parameter group, which also updates the tied parameters
        param->SetEstimatedValueTransformed(parametersRegular[entryParameter]);

        if (entryParameter < m_pParamGroup->m_NumRealParams) {
            // Real value. Transformation is permitted.
            parametersTemp.push_back(param->ConvertOutVal(parametersRegular[entryParameter]));
        } else {
            // Integer value. Send the rounded, clamped value stored by the parameter group
            parametersTemp.push_back(param->GetEstimatedValueTransformed());
        }
    }

    // Tied parameters, as updated by the values set above
    for (int entryParameter = 0; entryParameter < m_pParamGroup->m_NumTied; entryParameter++) {
        parametersTemp.push_back(m_pParamGroup->GetTiedParamPtr(entryParameter)->GetEstimatedValueTransformed());
    }

    // Send the index and parameters to the secondary worker as one message. The synchronous send waits until the worker starts receiving.
    MPI_Ssend(parametersTemp.data(), static_cast<int>(parametersTemp.size()), MPI_DOUBLE, workerRank, tag_data, MPI_COMM_WORLD);
}

/**************************************************************************************************************************************************************
FindInCache()

Returns the position of an alternative in the cache, or nothing if it is not there (or if caching is disabled).
**************************************************************************************************************************************************************/
std::optional<std::size_t> Algorithm::FindInCache(const std::vector<double>& alternative) {

    // The cache is only searched when caching is enabled
    if (!m_bCaching) {
        return std::nullopt;
    }

    // The first matching entry is used. Alternatives match only if every value is exactly equal.
    const auto itr = std::ranges::find(m_CacheMembers, alternative);
    if (itr == m_CacheMembers.end()) {
        return std::nullopt;                            // Not solved before
    }

    // Convert the iterator to a position, which also indexes the cached objectives
    return static_cast<std::size_t>(std::distance(m_CacheMembers.begin(), itr));
}

/**************************************************************************************************************************************************************
CacheSingleObjectiveResult()

Adds a solved alternative and its objective to the cache, if caching is enabled.
**************************************************************************************************************************************************************/
void Algorithm::CacheSingleObjectiveResult(const std::vector<double>& alternative, double objective) {
    if (m_bCaching) {
        // The two vectors are kept in step, so a position in one indexes the other
        m_CacheMembers.push_back(alternative);
        m_CacheObjectives.push_back(objective);
    }
}

/**************************************************************************************************************************************************************
StoreMultiObjectiveResult()

Stores the objectives of a solved alternative and adds the alternative to the cache, if caching is enabled.
**************************************************************************************************************************************************************/
void Algorithm::StoreMultiObjectiveResult(const std::vector<std::vector<double>>& parameters, std::vector<std::vector<double>>& objectives,
                                          int alternativeIndex, std::vector<double> result) {

    // Keep a copy for the cache before moving the result into place
    if (m_bCaching) {
        // The two vectors are kept in step, so a position in one indexes the other
        m_CacheMembers.push_back(parameters[alternativeIndex]);
        m_CacheMultiObjectives.push_back(result);
    }

    // Store the objectives at the same index as the alternative
    objectives[alternativeIndex] = std::move(result);
}

/**************************************************************************************************************************************************************
ManagePreserveBest()

Decides if the secondary worker that sent a result should preserve its model as the best. If the objective of the result improves on solutionObjective, the
worker is told to preserve its model, solutionObjective is updated, and the primary waits until the worker has finished; otherwise the worker is told not to.
Does nothing if PreserveBestModel is disabled, in which case the worker does not wait for an answer.
**************************************************************************************************************************************************************/
void Algorithm::ManagePreserveBest(double& solutionObjective, double alternativeObjective, MPI_Status mpiStatus) {

    // The worker only waits for an answer when PreserveBestModel is enabled
    if (!m_bPreserveModelBest) {
        return;
    }

    if (alternativeObjective < solutionObjective) {
        // New best: record it, tell the worker to preserve its model, and wait for confirmation
        solutionObjective = alternativeObjective;                   // Later results must beat this one
        SendWorkerPreserveBest(mpiStatus.MPI_SOURCE, true);         // MPI_SOURCE is the rank of the worker that sent the result
        ReceiveWorkerPreserveBest();                                // Wait, so two workers never overwrite the best model at once

    } else {
        // Tell the worker not to preserve its model
        SendWorkerPreserveBest(mpiStatus.MPI_SOURCE, false);
    }
}

/**************************************************************************************************************************************************************
SendWorkerPreserveBest()

Tells a secondary worker if it should preserve its model as the best.
**************************************************************************************************************************************************************/
void Algorithm::SendWorkerPreserveBest(int workerRank, bool preserveModel) {
    // MPI has no bool type, so send the decision as an int
    int transferValue = preserveModel ? 1 : 0;

    // Synchronous send: returns only once the worker has started receiving it
    MPI_Ssend(&transferValue, 1, MPI_INT, workerRank, tag_preserveBest, MPI_COMM_WORLD);
}

/**************************************************************************************************************************************************************
ReceiveWorkerPreserveBest()

Waits for the signal from a secondary worker that it has finished preserving its model.
**************************************************************************************************************************************************************/
void Algorithm::ReceiveWorkerPreserveBest() {
    // The value of the signal is not used
    int transferValue;

    // Only the worker that was told to preserve sends this signal, so any source will do
    MPI_Recv(&transferValue, 1, MPI_INT, MPI_ANY_SOURCE, tag_preserveBest, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

6. WARM START

The previous solves are read from the OstModel files of the previous run (see ReadWorkerFiles()). They are indexed [worker][solve][value], and each solve
holds the solve number, the objective and then the parameter values.

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
RestorePreviousSolves()

Restores the record of the model solves made by a previous run, for use when warm starting. Reads the OstModel files of the previous run, then:
- Sets the total number of solves, so that the solve count continues from the previous run.
- Loads the solves into the cache. The cache is only checked if caching is enabled in the input file.
Returns the number of solves made by each worker, which is passed to ConfigureWorkers() so that each worker continues its run numbering in its OstModel file
instead of starting a new file header.
**************************************************************************************************************************************************************/
std::vector<int> Algorithm::RestorePreviousSolves() {

    // Read the solves of each worker from its OstModel file. Without SolveOnPrimary there is no file for rank 0.
    const std::vector<std::vector<std::vector<double>>> previousSolves = ReadWorkerFiles(NumberOfProcesses(), m_bSolveOnPrimary);

    // Continue the total solve count from the previous run
    AdjustPrimaryCounts(previousSolves);

    // Load the previous solves into the cache
    UpdateCache(previousSolves);

    // Return the solve count of each worker to the calling function
    return AdjustSecondaryCounts(previousSolves);
}

/**************************************************************************************************************************************************************
FindPreviousBest()

Sets the best objective and alternative from the solves of a previous run. The first of several equal lowest objectives is the best.
**************************************************************************************************************************************************************/
void Algorithm::FindPreviousBest(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Best so far; any finite objective beats the starting value
    double bestObjectiveRestart = kInfinity;
    std::vector<double> bestParametersRestart;

    // Search every solve of every worker
    for (const auto& workerSolves : previousSolves) {
        for (const std::vector<double>& solve : workerSolves) {
            // solve[0] is the solve number and solve[1] the objective. A strict '<' keeps the first of equal objectives.
            if (solve[1] < bestObjectiveRestart) {
                // Update the objective and parameters (everything after the objective)
                bestObjectiveRestart = solve[1];
                bestParametersRestart.assign(solve.begin() + 2, solve.end());
            }
        }
    }

    // Set values into the algorithm class
    m_BestObjective = bestObjectiveRestart;
    m_BestAlternative = bestParametersRestart;
}

/**************************************************************************************************************************************************************
AdjustPrimaryCounts()

Sets the number of solves to the total number of solves of a previous run.
**************************************************************************************************************************************************************/
void Algorithm::AdjustPrimaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Count the solves of every worker
    int solveCounter = 0;
    for (const auto& workerSolves : previousSolves) {
        // One entry per solve made by this worker
        solveCounter += static_cast<int>(workerSolves.size());
    }

    // Continue the count from there
    m_NumSolves = solveCounter;
}

/**************************************************************************************************************************************************************
AdjustSecondaryCounts()

Returns the number of previous solves of each worker, indexed by rank. Without SolveOnPrimary the previous solves have no entry for the primary worker, so a
zero is added for rank 0.
**************************************************************************************************************************************************************/
std::vector<int> Algorithm::AdjustSecondaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Solve count of each rank
    std::vector<int> solveCounter;
    int startingIndex = 0;                              // First entry of previousSolves that is counted

    // Without SolveOnPrimary, the primary worker made no solves
    if (!m_bSolveOnPrimary) {
        solveCounter.push_back(0);                      // Rank 0
        startingIndex++;
    }

    // Count the solves of each remaining worker
    for (int entryWorker = startingIndex; entryWorker < std::ssize(previousSolves); entryWorker++) {
        // One entry per solve made by this worker
        solveCounter.push_back(static_cast<int>(previousSolves[entryWorker].size()));
    }

    // Indexed by rank, ready for ConfigureWorkers()
    return solveCounter;
}

/**************************************************************************************************************************************************************
UpdateCache()

Replaces the single objective cache with the solves of a previous run.
**************************************************************************************************************************************************************/
void Algorithm::UpdateCache(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Collect the objective and parameters of every solve
    std::vector<double> objectivesRestart;
    std::vector<std::vector<double>> parametersRestart;

    for (const auto& workerSolves : previousSolves) {
        for (const std::vector<double>& solve : workerSolves) {
            // solve[0] is the solve number, which the cache does not need
            objectivesRestart.push_back(solve[1]);                              // Objective
            parametersRestart.emplace_back(solve.begin() + 2, solve.end());     // Parameter values
        }
    }

    // Set values into the cache data, replacing anything already there
    m_CacheObjectives = std::move(objectivesRestart);
    m_CacheMembers = std::move(parametersRestart);
}

/**************************************************************************************************************************************************************
ParameterNames()

Returns the names of the parameters, in the order used by every parameter vector. Checkpoint files record these names so that a warm start can confirm that
the parameters have not changed.
**************************************************************************************************************************************************************/
std::vector<std::string> Algorithm::ParameterNames() {

    // One name per adjustable parameter, in parameter group order
    std::vector<std::string> names;
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        // Tied parameters are not included; they are computed from these
        names.emplace_back(m_pParamGroup->GetParamPtr(entryParameter)->GetName());
    }

    // Real parameters first, then integer parameters
    return names;
}


/**************************************************************************************************************************************************************
***************************************************************************************************************************************************************

7. DISABLED FUNCTIONS, KEPT FOR REFERENCE

***************************************************************************************************************************************************************
**************************************************************************************************************************************************************/

/**************************************************************************************************************************************************************
CheckGlobalSensitivity()

Checks that each observation is sensitive to at least one parameter over the range of possible parameter values. If an observation is not sensitive to any
parameters, a warning will be reported and the observation will be ignored in the calibration.

Also checks the sensitivity of each parameter. If a given parameter does not affect the objective function over the entire parameter range, a warning will
be reported and the parameter will be ignored in the calibration.

Todo: reenable this functionality. It still uses the legacy serial Execute() and C-style arrays.
**************************************************************************************************************************************************************/
/*void Algorithm::CheckGlobalSensitivity(void)
{
    if ((m_pObsGroup == NULL) || (m_pParamGroup == NULL)) return;
    if (m_bCheckGlobalSens == false) return;

    int i, j, nobs, nprm;
    double upr, lwr, Fupr, Flwr;
    double* pInit, * obs_sum, * prm_sum;
    double* ObsUpr, * ObsLwr;
    char tmp1[DEF_STR_SZ];
    UnchangeableString* obs_names, * prm_names;

    nobs = m_pObsGroup->GetNumObs();
    obs_sum = new double[nobs];
    ObsUpr = new double[nobs];
    ObsLwr = new double[nobs];
    obs_names = new UnchangeableString[nobs];

    nprm = m_pParamGroup->GetNumParams();
    pInit = new double[nprm];
    prm_sum = new double[nprm];
    prm_names = new UnchangeableString[nprm];

    //save intitial parameters
    m_pParamGroup->ReadParams(pInit);

    for (i = 0; i < nobs; i++)
    {
        obs_sum[i] = 0.00;
        obs_names[i] = m_pObsGroup->GetObsPtr(i)->GetName();
    }

    for (j = 0; j < nprm; j++)
    {
        prm_names[j] = m_pParamGroup->GetParamPtr(j)->GetName();
        upr = m_pParamGroup->GetParamPtr(j)->GetUprBnd();
        m_pParamGroup->GetParamPtr(j)->SetEstVal(upr);
        Fupr = Execute();

        //store computed observation values
        for (i = 0; i < nobs; i++)
        {
            ObsUpr[i] = m_pObsGroup->GetObsPtr(i)->GetComputedVal(true, true);
        }

        lwr = m_pParamGroup->GetParamPtr(j)->GetLwrBnd();
        m_pParamGroup->GetParamPtr(j)->SetEstVal(lwr);
        Flwr = Execute();

        //store computed observation values
        for (i = 0; i < nobs; i++)
        {
            ObsLwr[i] = m_pObsGroup->GetObsPtr(i)->GetComputedVal(true, true);
        }

        //store change in objective function
        prm_sum[j] = fabs(Fupr - Flwr);

        //accumulate changes in observation values
        for (i = 0; i < nobs; i++)
        {
            obs_sum[i] += fabs(ObsUpr[i] - ObsLwr[i]);
        }

        //restore parameter values
        m_pParamGroup->WriteParams(pInit);
    }

    //perform parameter sensitivity checks
    for (j = 0; j < nprm; j++)
    {
        if (prm_sum[j] <= NEARLY_ZERO)
        {
            sprintf(tmp1, "%s appears to be insensitive and has been set to a constant value", prm_names[j]);
            LogError(ERR_INS_PARM, tmp1);
            m_pParamGroup->ExcludeParam(prm_names[j]);
        }
    }

    //perform observation sensitivity checks: phase 1, log the warning messages
    for (i = 0; i < nobs; i++)
    {
        if (obs_sum[i] <= NEARLY_ZERO)
        {
            sprintf(tmp1, "%s appears to be insensitive and has been excluded from the calibration", obs_names[i]);
            LogError(ERR_INS_OBS, tmp1);
            m_pObsGroup->ExcludeObs(obs_names[i]);
        }
    }

    delete[] pInit;
    delete[] obs_sum;
    delete[] prm_sum;
    delete[] ObsUpr;
    delete[] ObsLwr;
    delete[] prm_names;
    delete[] obs_names;
} */
