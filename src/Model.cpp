/**************************************************************************************************************************************************************
File     : Model.cpp
Author   : L. Shawn Matott and Vijaykumar Raghavan
Copyright: 2003, L. Shawn Matott and Vijaykumar Raghavan

The Model class encapsulates the interaction of the Ostrich optimization tools with the externally executed modeling program. The class divides model
components into three groups: the parameter group, the observation group and the objective function group. In addition to being able to execute the model,
the Model class provides Ostrich algorithms with access to these groups.

Version History
03-09-03    lsm   added copyright information and initial comments.
08-20-03    lsm   created version history field and updated comments.
11-25-03    lsm   Modified to support long filenames in model executable.
03-05-04    lsm   added parallel model execution,
03-24-04    lsm   added support for internal models
07-08-04    lsm   added PATO hooks
08-17-04    lsm   RAM fragmentation fixes, metrics collection and reporting. Added template file check, added support for PATO.
12-02-04    lsm   Added support for Geometry parameters
01-18-05    lsm   Addded support for Generalized Constrained Optimization (GCOP)
01-18-05    lsm   Addded check for existence of model executable
10-22-05    lsm   Added support for SGI/IRIX environment, refined error handling
01-01-07    lsm   Added support for checking global sensitivity of parameters and observations; items that are not sensitive over the entire range of
                  parameter values are removed from consideration. To select this option, users enter the following line in the main configuration section:
                     CheckSensitivities   yes
01-01-07    lsm   Added support for surrogate-model approach to calibration, ranking and selection. To select this option, users enter the following line in
                  the main configuration section:
                     SurrogateApproach   yes
01-01-07    lsm   Added model initialization and bookkepping calls.
07-13-07    lsm   Added support for the EPA SuperMUSE cluster. To select this option, users enter the following line in the main configuration section:
                     SuperMUSE yes
                  Users must also define various parameters in the 'SuperMUSE' section of the input file (See SuperMUSE.h for details):
                     BeginSuperMUSE
                       OstrichTaskerHostName <host_name>
                       TaskFile         <file_name>
                       TempFile         <file_name>
                       SuccessFile      <file_name>
                       ErrorFile        <file_name>
                       ScriptFile       <file_name>
                       MaxJobTime       <integer>
                     EndSuperMUSE
03-20-2010   lsm   Added support for warm starting Ostrich using previously generated OstModel0.txt file.
**************************************************************************************************************************************************************/

// Include the header
#include "Model.h"

// Include C++ classes
#include <algorithm>                                                             // std::ranges::fill
#include <cmath>                                                                 // std::fabs
#include <cstdlib>                                                               // std::system, for the model and user scripts
#include <filesystem>                                                            // std::filesystem, for the model subdirectory
#include <format>                                                                // std::format
#include <fstream>                                                               // std::ifstream, for the cache
#include <iostream>                                                              // std::cout
#include <optional>                                                              // std::optional
#include <span>                                                                  // std::span, for the objectives of a multi-objective run
#include <string_view>                                                           // std::string_view
#include <system_error>                                                          // std::error_code

// Include MPI
#include <mpi.h>

// Include custom classes
#include "ObservationGroup.h"
#include "Observation.h"
#include "ResponseVarGroup.h"
#include "SurrogateParameterGroup.h"
#include "ParameterGroup.h"
#include "ParameterABC.h"
#include "FilePair.h"
#include "FileList.h"
#include "AccessConverter.h"
#include "NetCDFConverter.h"
#include "PumpAndTreat.h"
#include "DecisionModule.h"
#include "SuperMUSE.h"
#include "ParameterCorrection.h"
#include "GenConstrainedOpt.h"
#include "IsoParse.h"
#include "BoxCoxModel.h"
#include "Utility.h"
#include "WriteUtility.h"                                                        // OpenFileHandle, WriteText and FormatPreciseNumber (via WriteUtility2.h)
#include "ReadUtility.h"                                                         // ConfigFile, Field, Trimmed, ToLower, Contains, IsYes and ReadFieldValue
#include "Exception.h"
#include "SuperMuseUtility.h"


namespace {

// Objective function categories passed to the PreserveModel output script
constexpr UnchangeableString kObjFuncBest = "best";
constexpr UnchangeableString kObjFuncBehavioral = "behavioral";
constexpr UnchangeableString kObjFuncNonBehavioral = "non-behavioral";
constexpr UnchangeableString kObjFuncDominated = "dominated";
constexpr UnchangeableString kObjFuncNonDominated = "non-dominated";
constexpr UnchangeableString kObjFuncOther = "other";

// Output redirection appended to commands run through the shell. On Linux (bash, dash and csh) both output and errors are redirected.
#ifdef _WIN32
constexpr std::string_view kRedirectErrors = "";
#else
constexpr std::string_view kRedirectErrors = " 2>&1";
#endif

/**************************************************************************************************************************************************************
NextFileName()

Reads a file name starting at 'pos'. File names can contain spaces and end at a tab, a ';', the end of the line, or a carriage return / line feed. On return
'pos' is positioned after the name (and after the ';' separator, if present). Matches the parsing of Algorithm.cpp.
**************************************************************************************************************************************************************/
std::string NextFileName(std::string_view text, std::size_t& pos) {

    // Skip leading whitespace and separators
    while (pos < text.size() && (IsWhitespace(text[pos]) || text[pos] == ';')) { pos++; }

    // Read until a non-space whitespace character or a separator is reached
    const std::size_t start = pos;
    while (pos < text.size() && (text[pos] == ' ' || !IsWhitespace(text[pos])) && text[pos] != ';') { pos++; }
    std::string name(text.substr(start, pos - start));

    // Trim trailing spaces (required for Linux compatibility)
    name.erase(name.find_last_not_of(' ') + 1);

    // Skip past the separator to prevent future parse errors
    if (pos < text.size() && text[pos] == ';') { pos++; }
    return name;
}

/**************************************************************************************************************************************************************
CommandAfterToken()

Reads the executable or script named after the first token of a configuration line (for example 'ModelExecutable  <path>'), taking care to preserve the full
path even in the presence of long and space-separated filenames. A path containing a space is wrapped in quotes so it can be passed to the shell.
**************************************************************************************************************************************************************/
std::string CommandAfterToken(const std::string& line) {

    // The command follows the first space or tab after the token
    const std::size_t tokenStart = line.find_first_not_of(" \t");
    const std::size_t tokenEnd = (tokenStart == std::string::npos) ? std::string::npos : line.find_first_of(kWhitespace, tokenStart);
    if (tokenEnd == std::string::npos || line[tokenEnd] == '\r' || line[tokenEnd] == '\n') {
        LogError(ERR_FILE_IO, "Model() : Unexpected end of input");
        ExitProgram(1);
    }

    // Read the (possibly space-containing) name, wrapping it in quotes if needed
    std::size_t pos = tokenEnd;
    const std::string name = NextFileName(line, pos);
    if (name.find(' ') != std::string::npos) { return "\"" + name + "\""; }
    return name;
}

/**************************************************************************************************************************************************************
Unquoted()

Returns a command without the quotes added by CommandAfterToken(), for use as a path.
**************************************************************************************************************************************************************/
std::string Unquoted(const std::string& command) {

    if (command.size() >= 2 && command.front() == '"' && command.back() == '"') { return Trimmed(command.substr(1, command.size() - 2)); }
    return command;
}

/**************************************************************************************************************************************************************
StageToDirectory()

Copies a model executable or script into the model subdirectory, replacing any earlier copy. A failure is ignored here; the existence of the file is
checked separately.
**************************************************************************************************************************************************************/
void StageToDirectory(const std::string& command, const std::string& directory) {

    const std::filesystem::path source = Unquoted(command);
    std::error_code ignored;
    std::filesystem::copy_file(source, std::filesystem::path(directory) / source.filename(), std::filesystem::copy_options::overwrite_existing, ignored);
}

/**************************************************************************************************************************************************************
RequireFile()

Stops the program if the executable or script named by the command does not exist. The message names the file; an empty description logs the command
itself, as the model executable check always has.
**************************************************************************************************************************************************************/
void RequireFile(const std::string& command, std::string_view description) {

    const std::string path = Unquoted(command);
    if (std::filesystem::exists(path)) { return; }

    if (description.empty()) { LogError(ERR_FILE_IO, command.c_str()); }
    else { LogError(ERR_FILE_IO, std::format("File for {} (|{}|) not found", description, path).c_str()); }
    ExitProgram(1);
}

/**************************************************************************************************************************************************************
ProcessorRank()

MPI rank of this processor.
**************************************************************************************************************************************************************/
int ProcessorRank() {

    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
}

/**************************************************************************************************************************************************************
class ModelDirectory

Moves into the model subdirectory for the lifetime of the object and back out when it goes out of scope (including on an early return). Nothing is done
when the model runs in the current directory ('.').
**************************************************************************************************************************************************************/
class ModelDirectory {
public:
    explicit ModelDirectory(const std::string& directory) : m_bActive(!directory.starts_with('.')) {
        if (m_bActive) { std::filesystem::current_path(directory); }
    }
    ~ModelDirectory() {
        if (m_bActive) { std::filesystem::current_path(".."); }
    }
    ModelDirectory(const ModelDirectory&) = delete;
    ModelDirectory& operator=(const ModelDirectory&) = delete;

private:
    bool m_bActive;                                                              // true if the constructor moved into a subdirectory
};

} // namespace


/**************************************************************************************************************************************************************
GetObjFuncStr()
**************************************************************************************************************************************************************/
UnchangeableString Model::GetObjFuncStr() {

    return m_pObjFunc->GetObjFuncStr();
}

/**************************************************************************************************************************************************************
PerformParameterCorrections()
**************************************************************************************************************************************************************/
void Model::PerformParameterCorrections() {

    if (m_pParameterCorrection) { m_pParameterCorrection->Execute(); }
}

/**************************************************************************************************************************************************************
SaveBest()

Runs the user's PreserveBestModel script in the model subdirectory of the given processor.
**************************************************************************************************************************************************************/
void Model::SaveBest(int id) {

    if (!m_bSave) { return; }

    // Move to the model subdirectory, if needed, then run the script
    const ModelDirectory directory(m_DirPrefix.starts_with('.') ? m_DirPrefix : m_DirPrefix + std::to_string(id));
    std::system(m_SaveCmd.c_str());
}

/**************************************************************************************************************************************************************
PreserveModel()

Preserves the output of the latest model run, either with the built-in option (which archives everything that was not an input file or folder) or with
the user-supplied preservation command.
**************************************************************************************************************************************************************/
void Model::PreserveModel(int rank, int trial, int counter, IroncladString ofcat) {

    if (!m_bPreserveModelOutput) { return; }

    // Run the user-supplied preservation command
    if (!m_PreserveCmd.empty()) {
        const std::string command = std::format("{} {} {} {} {} > OstPreserveModelOut.txt{}", m_PreserveCmd, rank, trial, counter, ofcat, kRedirectErrors);
        std::system(command.c_str());
        return;
    }

    // Built-in option: the archive folder sits in the project directory, one level above the worker
    std::filesystem::path directory = std::filesystem::current_path().parent_path() / "archive";
    std::filesystem::create_directory(directory);

    // Worker folder, then the run folder (adjusted by one to align with the model output files)
    directory /= m_DirPrefix + std::to_string(rank);
    std::filesystem::create_directory(directory);
    directory /= "run_" + std::to_string(counter - 1);
    std::filesystem::create_directory(directory);

    // Copy the files from the worker to the archive, then remove the input files from the archive copy
    // TODO: Add an exclude operation to prevent copying unnecessary files
    std::filesystem::copy(std::filesystem::current_path(), directory, std::filesystem::copy_options::recursive);
    m_pFileCleanupList->Cleanup(directory);
}

/**************************************************************************************************************************************************************
 default CTOR
**************************************************************************************************************************************************************/
Model::Model() {

    RegisterModelPtr(this);

    // Get the current directory and the input filename
    const std::string inFileName = GetInFileName();
    UnmoveableString exeDirName = GetExeDirName();

#ifdef _WIN32
    m_pFileCleanupList = std::make_unique<FileList>("Ostrich.exe");
#else
    m_pFileCleanupList = std::make_unique<FileList>("Ostrich");
#endif

    // Read the input file into memory
    ConfigFile config(inFileName, "Model::CTOR");

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Check for critical entries, entries which have no reasonable defaults
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Find("BeginFilePairs");
    config.Find("EndFilePairs");
    config.Rewind();
    config.Find("ModelExecutable");

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in and create the directory from which the model will be run.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    std::optional<std::string> subdirLine = config.Check("ModelSubdir");
    if (!subdirLine) { subdirLine = config.Check("ModelSubDir"); }

    if (subdirLine) {
        // The directory follows the 11 character token
        const std::string line = Trimmed(*subdirLine);
        if (line.size() < 12) {
            LogError(ERR_IN_PARSE, "Bad ModelSubdir");
            ExitProgram(1);
        }
        std::string subdir = Trimmed(std::string_view(line).substr(11));

        // Strip surrounding quotes
        if (subdir.starts_with('"')) { subdir.erase(0, 1); }
        if (subdir.ends_with('"')) { subdir.pop_back(); }
        m_DirPrefix = Trimmed(subdir);
    }

    // The directory of this processor is the prefix followed by the processor rank
    std::string modelDir = ".";
    if (!m_DirPrefix.starts_with('.')) {
        modelDir = m_DirPrefix + std::to_string(ProcessorRank());
        std::error_code ignored;
        std::filesystem::create_directories(modelDir, ignored);
    }

    // Store into the shared executable directory buffer
    const std::size_t count = modelDir.copy(exeDirName, DEF_STR_SZ - 1);
    exeDirName[count] = '\0';
    const bool bSubdir = !modelDir.starts_with('.');

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in the model executable, modifying so that output is redirected to a file. Also, copy the executable file to the
    directory of execution.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    std::string command = CommandAfterToken(config.Find("ModelExecutable"));

    // An internal model is a function call and ends in '()'
    m_InternalModel = command.ends_with("()");

    if (!m_InternalModel) {
        // Save the executable file name (without its path) so Ostrich can cleanup after itself when copying files around. The closing quote of a
        // quoted path is kept, and the opening quote restored.
        const std::size_t separator = command.find_last_of("\\/");
        if (separator != std::string::npos && separator > 0) {
            std::string fileName = command.substr(separator + 1);
            if (command.starts_with('"')) { fileName.insert(0, 1, '"'); }
            m_pFileCleanupList->Insert(fileName.c_str());
        }

        // Copy the executable to the model subdirectory, then make sure it exists
        if (bSubdir) { StageToDirectory(command, modelDir); }
        RequireFile(command, "");

        // Redirect the output of the model
        command += std::format(" > {}{}", GetOstExeOut(), kRedirectErrors);
    }
    m_ExecCmd = command;

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in the 'File Pairs': a set of template files and their model equivalents.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    config.Find("BeginFilePairs");
    for (std::string line = config.Next(); !Contains(line, "EndFilePairs"); line = config.Next()) {
        if (!Contains(line, ";") && !Contains(line, "\t")) {
            LogError(ERR_FILE_IO, "Model::CTOR(): missing separator (;) in file pair.");
        }

        // Template file, then model input file (in the model subdirectory, if one is used)
        std::size_t pos = 0;
        const std::string templateName = NextFileName(line, pos);
        std::string modelName = NextFileName(line, pos);
        if (bSubdir) { modelName = (std::filesystem::path(modelDir) / modelName).string(); }

        NEW_PRINT("FilePair", 1);
        FilePair* pFilePair = new FilePair(templateName.c_str(), modelName.c_str());
        MEM_CHECK(pFilePair);
        AddFilePair(pFilePair);
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in any extra model files, these will need to be copied to the model subdirectory.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (config.Check("BeginExtraFiles")) {
        // Make sure the end token exists
        config.Find("EndExtraFiles");
        config.Rewind();
        config.Find("BeginExtraFiles");

        for (std::string line = config.Next(); !Contains(line, "EndExtraFiles"); line = config.Next()) {
            // Extra file, added to the cleanup list
            std::size_t pos = 0;
            const std::string extraFile = NextFileName(line, pos);
            m_pFileCleanupList->Insert(extraFile.c_str());

            // Copy the file into the model subdirectory
            if (bSubdir) {
                const std::filesystem::path currentPath = std::filesystem::current_path();
                std::filesystem::copy_file(currentPath / extraFile, currentPath / modelDir / extraFile, std::filesystem::copy_options::overwrite_existing);
            }
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in any extra model folders, these will need to be copied (along with their contents) to the model subdirectory.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (config.Check("BeginExtraDirs")) {
        // Make sure the end token exists
        config.Find("EndExtraDirs");
        config.Rewind();
        config.Find("BeginExtraDirs");

        for (std::string line = config.Next(); line != "EndExtraDirs"; line = config.Next()) {
            // Extra dir
            std::size_t pos = 0;
            const std::string extraDir = NextFileName(line, pos);

            // Copy the directory contents only when running in a model subdirectory
            if (bSubdir) {
                const std::filesystem::path currentPath = std::filesystem::current_path();
                const std::filesystem::path sourcePath = currentPath / extraDir;
                const std::filesystem::path workerPath = currentPath / modelDir / extraDir;
                std::filesystem::create_directories(workerPath);
                std::filesystem::copy(sourcePath, workerPath, std::filesystem::copy_options::recursive | std::filesystem::copy_options::overwrite_existing);

                // Add every file within the directory (relative to the current directory) to the cleanup list
                for (const auto& entry : std::filesystem::recursive_directory_iterator(sourcePath)) {
                    if (!entry.is_directory()) {
                        m_pFileCleanupList->Insert(entry.path().lexically_relative(currentPath).string().c_str());
                    }
                }
            }
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in diskless model
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("DisklessModel")) {
        if (IsYes(*line)) { m_bDiskless = true; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in the name of the batch file to run whenever a new 'best' solution is found.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("PreserveBestModel")) {
        //line format = 'PreserveBestModel   <var>'
        const std::string script = CommandAfterToken(*line);
        if (bSubdir) { StageToDirectory(script, modelDir); }
        RequireFile(script, "saving best solution");

        m_bSave = true;
        m_SaveCmd = std::format("{} > OstSaveOut.txt{}", script, kRedirectErrors);
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Check for alternate objective function (default is WSSE)
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("ObjectiveFunction")) {
        const std::string name = ToLower(Field(*line, 1));
        if (Contains(name, "user")) { m_ObjFuncId = OBJ_FUNC_USER; }
        else if (Contains(name, "sawe")) { m_ObjFuncId = OBJ_FUNC_SAWE; }
        else if (Contains(name, "wsse")) { m_ObjFuncId = OBJ_FUNC_WSSE; }
        else if (Contains(name, "pato")) { m_ObjFuncId = OBJ_FUNC_PATO; }
        else if (Contains(name, "gcop")) { m_ObjFuncId = OBJ_FUNC_GCOP; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in flags to check sensitivities and to use surrogate models
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("CheckSensitivities")) {
        if (IsYes(*line)) { m_bCheckGlobalSens = true; }
    }

    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SurrogateApproach")) {
        if (IsYes(*line)) { m_bUseSurrogates = true; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in flag to use SuperMUSE. The SuperMUSE class reads its own section of the input file through a FILE*.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    bool bSMUSE = false;
    if (const std::optional<std::string> line = config.Check("SuperMUSE")) {
        if (IsYes(*line)) {
            FileHandle inFile = OpenFileHandle(inFileName, "r");
            if (!inFile) { FileOpenFailure("Model::CTOR", inFileName.c_str()); }
            EnableSuperMUSE();
            InitSuperMUSE(inFile.get(), this);
            bSMUSE = true;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in flag to preserve model output files. This only applies if a model subdirectory is used.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("PreserveModelOutput")) {
        const std::string setting = ToLower(Trimmed(Field(*line, 1)));
        if (setting == "yes") {
            m_bPreserveModelOutput = true;
        }
        else if (setting == "no") {
            m_bPreserveModelOutput = false;
        }
        else {
            // A PreserveModelOutput script: line format = 'PreserveModelOutput  <var>'
            const std::string script = CommandAfterToken(*line);
            if (bSubdir) { StageToDirectory(script, modelDir); }
            RequireFile(script, "preserving model output");

            m_bPreserveModelOutput = true;
            m_PreserveCmd = script;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in warm start flag. This only applies if we want to restart Ostrich from a previously aborted or interrupted run in
    which the OstModel0.txt file has been preserved.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("OstrichWarmStart")) {
        if (IsYes(*line)) {
            std::cout << "Warm Start has been activated\n";
            std::cout << "Ostrich will resume a pervious search.\n";
            m_bWarmStart = true;
            RestoreRandomSeed();
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in caching flag. This only applies if we want to search the history of model evaluations (stored in OstModel0.txt)
    prior to running the model. If the candidate solution has already been evaluated, it will be found in the cache and so
    we won't have to run the model.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("OstrichCaching")) {
        if (IsYes(*line)) { m_bCaching = true; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in number of digits of precision in I/O.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("NumDigitsOfPrecision")) {
        ReadFieldValue(*line, 1, m_Precision);
        if ((m_Precision < 1) || (m_Precision > 32)) {
            LogError(ERR_FILE_IO, "Invalid precision setting - defaulting to 6 digits.");
            m_Precision = 6;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in telescoping strategy, if any.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("TelescopingStrategy")) {
        const std::string strategy = ToLower(Field(*line, 1));
        if (strategy == "convex-power") { m_Telescope = TSCOPE_PVEX; }
        else if (strategy == "convex") { m_Telescope = TSCOPE_CVEX; }
        else if (strategy == "linear") { m_Telescope = TSCOPE_LINR; }
        else if (strategy == "concave") { m_Telescope = TSCOPE_CAVE; }
        else if (strategy == "delayed-concave") { m_Telescope = TSCOPE_DCVE; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in BoxCox transformation, if any. A value that is not a number reads as zero, as atof() did.
    --------------------------------------------------------------------------------------------------------------------------
    */
    bool bBoxCox = false;
    double boxCoxValue = 1.00;
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("BoxCoxTransformation")) {
        if (ToLower(Field(*line, 1)) == "extract") {
            boxCoxValue = ExtractBoxCoxValue();
        }
        else {
            boxCoxValue = 0.00;
            ReadFieldValue(*line, 1, boxCoxValue);
        }
        bBoxCox = true;
    }

    if (bSMUSE) { CleanSuperMUSE(); }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in database conversion information.
    --------------------------------------------------------------------------------------------------------------------------
    */
    // The converters that are not used are not deleted; see m_DbaseList in Model.h
    DatabaseABC* accessDbase = new AccessConverter();
    DatabaseABC* netcdfDbase = new NetCDFConverter();
    MEM_CHECK(accessDbase);
    MEM_CHECK(netcdfDbase);
    if (accessDbase->ReadFromFile()) {
        NEW_PRINT("AccessConverter", 1);
        AddDatabase(accessDbase);
    }
    else if (netcdfDbase->ReadFromFile()) {
        NEW_PRINT("NetCDFConverter", 1);
        AddDatabase(netcdfDbase);
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Create the parameter and observation groups, and the objective function
    --------------------------------------------------------------------------------------------------------------------------
    */
    NEW_PRINT("ParameterGroup", 1);
    m_pParamGroup = std::make_unique<ParameterGroup>(true);

    // Check bounds on parameter group
    m_pParamGroup->CheckBounds();

    if ((m_ObjFuncId == OBJ_FUNC_WSSE) || (m_ObjFuncId == OBJ_FUNC_SAWE)) {
        NEW_PRINT("ObservationGroup", 1);
        m_pObsGroup = std::make_unique<ObservationGroup>();
    }

    // Setup the objective function
    if (m_ObjFuncId == OBJ_FUNC_WSSE) {
        NEW_PRINT("WSSE", 1);
        m_pObjFunc = std::make_unique<WSSE>(m_pObsGroup.get(), bBoxCox, boxCoxValue);
    }
    else if (m_ObjFuncId == OBJ_FUNC_SAWE) {
        NEW_PRINT("SAWE", 1);
        m_pObjFunc = std::make_unique<SAWE>(m_pObsGroup.get());
    }
    else if (m_ObjFuncId == OBJ_FUNC_PATO) {
        NEW_PRINT("PATO", 1);
        m_pObjFunc = std::make_unique<PATO>(m_pParamGroup.get());
    }
    else if (m_ObjFuncId == OBJ_FUNC_GCOP) {
        NEW_PRINT("GCOP", 1);
        m_pObjFunc = std::make_unique<GCOP>(m_pParamGroup.get());
    }
    else { /* OBJ_FUNC_USER */
        NEW_PRINT("USER", 1);
        m_pObjFunc = std::make_unique<UserObjFunc>(GetOstExeOut());
    }

    if (m_pObjFunc->CalcMultiObjFunc(nullptr, -1) > 1) { m_bMultiObjProblem = true; }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Initialize surrogate models, if the surrogate-based approach is enabled.
    --------------------------------------------------------------------------------------------------------------------------
    */
    if (m_bUseSurrogates) { m_pDecision = std::make_unique<DecisionModule>(this); }

    CheckGlobalSensitivity();

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Setup parameter corrections, if any
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (config.Check("BeginParameterCorrection")) { m_pParameterCorrection = std::make_unique<ParameterCorrection>(m_pParamGroup.get()); }

    IncCtorCount();
} /* end default CTOR */

/**************************************************************************************************************************************************************
 DTOR
**************************************************************************************************************************************************************/
Model::~Model() {

    DBG_PRINT("Model::DTOR");
    Destroy();
}

/**************************************************************************************************************************************************************
Destroy()

Free up memory. Safe to call more than once.
**************************************************************************************************************************************************************/
void Model::Destroy() {

    // Release the owned groups and lists, in the order they were originally freed
    m_pObsGroup.reset();
    m_pParamGroup.reset();
    m_pParameterCorrection.reset();
    m_pObjFunc.reset();
    m_FileList.reset();
    m_DbaseList = nullptr;                                                       // Not owned; see Model.h
    m_ExecCmd.clear();
    m_SaveCmd.clear();
    m_PreserveCmd.clear();
    m_CurMultiObjF.clear();
    m_bSave = false;
    m_pDecision.reset();

    // Clean up the remaining files in the model subdirectory, if one was used
    if (m_pFileCleanupList) {
        const std::filesystem::path directory = GetExeDirName();
        if (directory != std::filesystem::path(".")) { m_pFileCleanupList->Cleanup(directory); }
        m_pFileCleanupList.reset();

        // Cleanup diskless data if needed
        DisklessIsotherm(nullptr, nullptr);
        DisklessMcCammon(nullptr, nullptr);

        IncDtorCount();
    }
}

/**************************************************************************************************************************************************************
GetObjFuncPtr()

Returns a pointer to the objective function.
**************************************************************************************************************************************************************/
ObjectiveFunction* Model::GetObjFuncPtr() {

    return m_pObjFunc.get();
}

/**************************************************************************************************************************************************************
GetCounter()

Returns the number of times the model has been executed
**************************************************************************************************************************************************************/
int Model::GetCounter() {

    return m_Counter;
}

/**************************************************************************************************************************************************************
SetCounter()

Sets the number of model executions. Resetting the counter to zero restarts the OstModel file (its heading is written again).
**************************************************************************************************************************************************************/
void Model::SetCounter(int count) {

    m_Counter = count;
    m_firstCall = (m_Counter == 0);
}

/**************************************************************************************************************************************************************
AddFilePair()

Adds a file pair to the model file pair list, which takes ownership of it.
**************************************************************************************************************************************************************/
void Model::AddFilePair(FilePair* pFilePair) {

    if (!m_FileList) { m_FileList.reset(pFilePair); }
    else { m_FileList->InsertPair(pFilePair); }
}

/**************************************************************************************************************************************************************
AddDatabase()

Adds a database conversion to the list.
**************************************************************************************************************************************************************/
void Model::AddDatabase(DatabaseABC* pDbase) {

    if (m_DbaseList == nullptr) { m_DbaseList = pDbase; }
    else { m_DbaseList->InsertDbase(pDbase); }
}

/**************************************************************************************************************************************************************
GetObsGroupPtr()

Returns the observation group pointer
**************************************************************************************************************************************************************/
ObservationGroup* Model::GetObsGroupPtr() {

    return m_pObsGroup.get();
}

/**************************************************************************************************************************************************************
GetParamGroupPtr()

Returns the parameter group pointer.
**************************************************************************************************************************************************************/
ParameterGroup* Model::GetParamGroupPtr() {

    return m_pParamGroup.get();
}

/**************************************************************************************************************************************************************
Execute()

Executes the model (or surrogate) and returns the objective function value.
**************************************************************************************************************************************************************/
double Model::Execute() {

    double F = 0.0;
    if (m_bDiskless && m_InternalModel && (m_Counter > 0)) { F = DisklessExecute(); }
    else if (!m_bUseSurrogates) { F = StdExecute(0.00); }
    else { F = m_pDecision->Execute(); }

    // If desired update log of residuals
    WriteIterationResiduals();
    return F;
}

/**************************************************************************************************************************************************************
Execute()

Executes the model and returns a vector of objective function values in pF (which must hold nObj values).
**************************************************************************************************************************************************************/
void Model::Execute(double* pF, int nObj) {

    // Initialize costs
    const std::span<double> objectives(pF, static_cast<std::size_t>(nObj));
    std::ranges::fill(objectives, NEARLY_HUGE);

    // Exit early if the user has requested program termination
    if (IsQuit()) { return; }

    const int rank = ProcessorRank();
    const std::string dirName = GetExeDirName();

    // Increment the number of times the model has been executed
    m_Counter++;

    // Make substitution of parameters into model input files
    for (FilePair* pCur = m_FileList.get(); pCur != nullptr; pCur = pCur->GetNext()) { m_pParamGroup->SubIntoFile(pCur->GetPipe()); }

    {
        // Move to the model subdirectory, if needed; the ModelDirectory moves back out at the end of this block
        const ModelDirectory directory(dirName);

        // Make substitution of parameters into model input databases
        if (m_DbaseList != nullptr) { m_pParamGroup->SubIntoDbase(m_DbaseList); }

        // Invoke system command to execute the model
        std::system(m_ExecCmd.c_str());

        // Extract computed responses from model output database(s): first clean up ASCII files, then convert the responses
        for (DatabaseABC* pCur = m_DbaseList; pCur != nullptr; pCur = pCur->GetNext()) { pCur->DeleteASCIIFile(); }
        for (DatabaseABC* pCur = m_DbaseList; pCur != nullptr; pCur = pCur->GetNext()) { pCur->ReadResponse(); }

        // Extract computed observations from model output file(s), then compute the objectives
        if (m_pObsGroup) { m_pObsGroup->ExtractVals(); }
        m_pObjFunc->CalcMultiObjFunc(pF, nObj);
    }

    // Categorize the objectives from the project directory, where the model output file is kept
    UnchangeableString pCatStr = GetObjFuncCategory(pF, nObj);

    // Preserve model output, if desired, from the model subdirectory
    {
        const ModelDirectory directory(dirName);
        PreserveModel(rank, GetTrialNumber(), m_Counter, pCatStr);
    }

    // Output results (first objective, others should be tagged as augmented responses)
    m_CurObjFuncVal = pF[0];

    // Store copy of latest result, needed for printing purposes
    m_CurMultiObjF.assign(objectives.begin(), objectives.end());
    Write(m_CurObjFuncVal);
}

/**************************************************************************************************************************************************************
DisklessExecute()

Executes an internal model without using I/O.
**************************************************************************************************************************************************************/
double Model::DisklessExecute() {

    // Increment the number of times the model has been executed
    m_Counter++;

    if (m_ExecCmd == "Isotherm()") { DisklessIsotherm(m_pParamGroup.get(), m_pObsGroup.get()); }
    else if (m_ExecCmd == "McCammon()") { DisklessMcCammon(m_pParamGroup.get(), m_pObsGroup.get()); }
    else if (m_ExecCmd == "Kinniburgh()") { DisklessKinniburgh(m_pParamGroup.get(), m_pObsGroup.get()); }
    else { return 0.00; }

    // Compute obj. func.
    m_CurObjFuncVal = m_pObjFunc->CalcObjFunc();
    return m_CurObjFuncVal;
}

/**************************************************************************************************************************************************************
Execute()

Executes the model (or surrogate) and returns the objective function value. Incorporates a penalty function for violation of parameter bounds.

NOT compatible with surrogate-based appraoch.
**************************************************************************************************************************************************************/
double Model::Execute(double viol) {

    return StdExecute(viol);
}

/**************************************************************************************************************************************************************
GetObjFuncCategory()

Determine the obj. func. category argument to pass to the PreserveModel script.
**************************************************************************************************************************************************************/
UnchangeableString Model::GetObjFuncCategory(double* pF, int nObj) {

    switch (GetProgramType()) {
    // Single objective optimizers
    case GA_PROGRAM:
    case BGA_PROGRAM:
    case SA_PROGRAM:
    case CSA_PROGRAM:
    case VSA_PROGRAM:
    case PSO_PROGRAM:
    case PSO_LEV_PROGRAM:
    case LEV_PROGRAM:
    case POWL_PROGRAM:
    case BIS_PROGRAM:
    case STEEP_PROGRAM:
    case FLRV_PROGRAM:
    case DDS_PROGRAM:
    case GMLMS_PROGRAM:
    case SCEUA_PROGRAM:
    case DDDS_PROGRAM:
    case SMP_PROGRAM:
    case PDDS_PROGRAM:
    case APPSO_PROGRAM:
    case BEERS_PROGRAM:
        if ((m_Counter <= 1) || (pF[0] < GetBestObjFunc(m_pParamGroup->GetNumParams()))) { return kObjFuncBest; }
        return kObjFuncOther;

    // Rejection samplers
    case RJSMP_PROGRAM:
    case METRO_PROGRAM:
        return kObjFuncOther;

    // Behavioral samplers
    case GLUE_PROGRAM:
    case DDSAU_PROGRAM:
        if (pF[0] < GetObjFuncThreshold()) { return kObjFuncBehavioral; }
        return kObjFuncNonBehavioral;

    // Multi-objective optimizers
    case SMOOTH_PROGRAM:
    case PADDS_PROGRAM:
    case PARA_PADDS_PROGRAM:
        if ((m_Counter <= 1) || IsNonDominated(pF, nObj)) { return kObjFuncNonDominated; }
        return kObjFuncDominated;

    // Miscellaneous
    default:
        return kObjFuncOther;
    }
}

/**************************************************************************************************************************************************************
Bookkeep()

Performs bookkeeping operations related to parallel executing.
   if bFinal == true, iteration is complete so collect metrics
   if bFinal == false, in the middle of iteration, share information between processors
**************************************************************************************************************************************************************/
void Model::Bookkeep(bool bFinal) {

    const int id = ProcessorRank();
    int nprocs = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    if (nprocs == 1) { return; }

    if (m_bUseSurrogates) { m_pDecision->Bookkeep(bFinal); }

    // Collect total evals
    if (bFinal) {
        for (int entryProcessor = 1; entryProcessor < nprocs; entryProcessor++) {
            int count = m_Counter;
            MPI_Bcast(&count, 1, MPI_INT, entryProcessor, MPI_COMM_WORLD);
            if (id == 0) { m_Counter += count; }
        }
    }
}

/**************************************************************************************************************************************************************
StdExecute()

Executes the standard (complex) model and returns the objective function value.
**************************************************************************************************************************************************************/
double Model::StdExecute(double viol) {

    // Exit early if the user has requested program termination
    if (IsQuit()) { return NEARLY_HUGE; }

    const int rank = ProcessorRank();
    const std::string dirName = GetExeDirName();

    // Increment the number of times the model has been executed
    m_Counter++;

    // Adjust geometries to conform to topology rules; false is returned if the topology cannot be 'fixed'
    if (!m_pParamGroup->FixGeometry()) { LogError(ERR_MODL_EXE, "Could not correct model topology"); }

    // Make substitution of parameters into model input files
    for (FilePair* pCur = m_FileList.get(); pCur != nullptr; pCur = pCur->GetNext()) { m_pParamGroup->SubIntoFile(pCur->GetPipe()); }

    // If caching is enabled, attempt to read the model evaluation from the OstModel0.txt file in the project directory
    double val = 0.0;
    if (m_bCaching && CheckCache(&val)) {
        m_NumCacheHits++;
    }
    else {
        // Move to the model subdirectory, if needed; the ModelDirectory moves back out at the end of this block
        const ModelDirectory directory(dirName);

        // Make substitution of parameters into model input databases
        if (m_DbaseList != nullptr) { m_pParamGroup->SubIntoDbase(m_DbaseList); }

        if (m_InternalModel) {
            if (m_ExecCmd == "Isotherm()") { Isotherm(m_bDiskless); }
            else if (m_ExecCmd == "Orear()") { Orear(); }
            else if (m_ExecCmd == "McCammon()") { McCammon(m_bDiskless); }
            else if (m_ExecCmd == "Kinniburgh()") { Kinniburgh(m_bDiskless); }
            else if (m_ExecCmd == "AdvancedKinniburgh()") { AdvancedKinniburgh(); }
            else if (m_ExecCmd == "BoxCox()") { BoxCoxModel(); }
            else {
                LogError(ERR_BAD_ARGS, "Unknown internal model");
                ExitProgram(1);
            }
        }
        else {
            // Invoke system command to execute the model
            std::system(m_ExecCmd.c_str());
        }

        // Extract computed responses from model output database(s): first clean up ASCII files, then convert the responses
        for (DatabaseABC* pCur = m_DbaseList; pCur != nullptr; pCur = pCur->GetNext()) { pCur->DeleteASCIIFile(); }
        for (DatabaseABC* pCur = m_DbaseList; pCur != nullptr; pCur = pCur->GetNext()) { pCur->ReadResponse(); }

        // Extract computed observations from model output file(s), then compute the obj. func.
        if (m_pObsGroup) { m_pObsGroup->ExtractVals(); }
        val = m_pObjFunc->CalcObjFunc();

        // Add in penalty for violation of parameter bounds
        val += viol * MyMax(1.00, val);

        // Categorize the obj. func., then preserve model output, if desired
        UnchangeableString pCatStr = GetObjFuncCategory(&val, 1);
        PreserveModel(rank, GetTrialNumber(), m_Counter, pCatStr);
    }

    // Output results
    Write(val);
    m_CurObjFuncVal = val;
    return val;
}

/**************************************************************************************************************************************************************
CheckCache()

Attempt to read a previous result stored in the OstModel0.txt file. Each row holds the run number, the objective function value, then the parameter values.
If a row matches the current parameters, the corresponding obj. function value is stored in val and true is returned. Otherwise the function returns false
and val is unchanged. Rows that are not numeric (the heading) are skipped.
**************************************************************************************************************************************************************/
bool Model::CheckCache(double* val) {

    ParameterGroup* pGroup = GetParamGroupPtr();
    if (pGroup == nullptr) { return false; }
    const int np = pGroup->GetNumParams();

    std::ifstream cacheFile("OstModel0.txt");
    if (!cacheFile) { return false; }

    for (std::string line; std::getline(cacheFile, line);) {
        // Run number and objective function value, then one value per parameter
        const std::vector<std::string> tokens = SplitTokens(line);
        if (tokens.size() < static_cast<std::size_t>(np) + 2) { continue; }
        const std::optional<double> objFunc = ParseDouble(tokens[1]);
        if (!objFunc) { continue; }

        // Compare each parameter with its current value
        bool bFound = true;
        for (int entryParameter = 0; entryParameter < np; entryParameter++) {
            ParameterABC* pParam = pGroup->GetParamPtr(entryParameter);
            const std::optional<double> stored = ParseDouble(tokens[entryParameter + 2]);
            if (!stored || std::fabs(pParam->ConvertInVal(*stored) - pParam->GetEstimatedValueTransformed()) > 1E-10) {
                bFound = false;
                break;
            }
        }

        if (bFound) {
            *val = *objFunc;
            return true;
        }
    }
    return false;
}

/**************************************************************************************************************************************************************
GatherTask()

Read output file of a SuperMUSE task (stored in pDir directory) and compute the associated objective function.
**************************************************************************************************************************************************************/
double Model::GatherTask(char* pDir) {

    // Increment the number of times the model has been executed
    m_Counter++;

    double val = 0.0;
    {
        // Move to the task subdirectory
        std::filesystem::current_path(pDir);

        // Extract computed observations from model output file(s), then compute the obj. func.
        if (m_pObsGroup) { m_pObsGroup->ExtractVals(); }
        val = m_pObjFunc->CalcObjFunc();

        // Move out of the task subdirectory
        std::filesystem::current_path("..");
    }

    // Output results
    Write(val);
    m_CurObjFuncVal = val;
    return val;
}

/**************************************************************************************************************************************************************
Write()

Store parameter and objective function value to the model output file (OstModel<rank>.txt).
**************************************************************************************************************************************************************/
void Model::Write(double objFuncVal) {

    // Response variables of the objective function, if it has any
    ResponseVarGroup* pRespVarGroup = nullptr;
    if (m_pObjFunc) { pRespVarGroup = static_cast<ResponseVarGroup*>(m_pObjFunc->GetResponseVarGroup()); }

    const std::string fileName = std::format("OstModel{}.txt", ProcessorRank());

    // On the first call, start a new file (unless warm starting) and write the heading
    if (m_firstCall) {
        if (!m_bWarmStart && std::filesystem::exists(fileName)) {
            std::error_code error;
            if (!std::filesystem::remove(fileName, error)) {
                LogError(ERR_FILE_IO, "Write(): Couldn't delete OstModel.txt file");
                ExitProgram(1);
            }
        }
        m_firstCall = false;

        FileHandle headingFile = OpenFileHandle(fileName, "a+");
        if (!headingFile) {
            LogError(ERR_FILE_IO, "Write(): Couldn't open OstModel.txt file");
            ExitProgram(1);
        }
        WriteText(headingFile.get(), m_bMultiObjProblem ? "Run   " : "Run   obj.function   ");
        if (m_pObsGroup) { m_pObsGroup->Write(headingFile.get(), WRITE_BNR, nullptr); }
        if (pRespVarGroup != nullptr) { pRespVarGroup->Write(headingFile.get(), WRITE_BNR); }
        m_pParamGroup->Write(headingFile.get(), WRITE_BNR);
        WriteText(headingFile.get(), "\n");
    }

    // Write the row of this run. A FILE* is used because the groups write their values through one.
    FileHandle outputFile = OpenFileHandle(fileName, "a+");
    if (!outputFile) { return; }
    WriteText(outputFile.get(), std::format("{:<4}  ", m_Counter));
    if (!m_bMultiObjProblem) { WriteText(outputFile.get(), FormatPreciseNumber(objFuncVal) + "  "); }

    double* pMultiObj = m_CurMultiObjF.empty() ? nullptr : m_CurMultiObjF.data();
    if (m_pObsGroup) { m_pObsGroup->Write(outputFile.get(), WRITE_SCI, pMultiObj); }
    if (pRespVarGroup != nullptr) { pRespVarGroup->Write(outputFile.get(), WRITE_SCI); }
    m_pParamGroup->Write(outputFile.get(), WRITE_SCI);
    WriteText(outputFile.get(), "\n");
}

/**************************************************************************************************************************************************************
WriteMetrics()
**************************************************************************************************************************************************************/
void Model::WriteMetrics(std::FILE* pFile) {

    if (m_bUseSurrogates) {
        m_pDecision->WriteMetrics(pFile);
        return;
    }

    // Name of the telescoping strategy
    std::string_view strategy = "none";
    switch (m_Telescope) {
    case TSCOPE_PVEX: strategy = "convex-power"; break;
    case TSCOPE_CVEX: strategy = "convex"; break;
    case TSCOPE_LINR: strategy = "linear"; break;
    case TSCOPE_CAVE: strategy = "concave"; break;
    case TSCOPE_DCVE: strategy = "delayed-concave"; break;
    default: break;
    }

    std::string text = std::format("Total Evals             : {}\n", m_Counter);
    text += std::format("Telescoping Strategy    : {}\n", strategy);
    if (m_bCaching) { text += std::format("Cache Hits              : {}\n", m_NumCacheHits); }
    WriteText(pFile, text);

    if (m_pParameterCorrection) { m_pParameterCorrection->WriteMetrics(pFile); }
}

/**************************************************************************************************************************************************************
CheckGlobalSensitivity()

Checks that each observation is sensitive to at least one parameter over the range of possible parameter values. If an observation is not sensitive to any
parameters, a warning will be reported and the observation will be ignored in the calibration.

Also checks the sensitivity of each parameter. If a given parameter does not affect the objective function over the entire parameter range, a warning will
be reported and the parameter will be ignored in the calibration.
**************************************************************************************************************************************************************/
void Model::CheckGlobalSensitivity() {

    if (!m_pObsGroup || !m_pParamGroup) { return; }
    if (!m_bCheckGlobalSens) { return; }

    const int nobs = m_pObsGroup->GetNumObs();
    const int nprm = m_pParamGroup->GetNumParams();

    // Names are copied, since excluding a parameter or observation may release the object that holds its name
    std::vector<std::string> obsNames(static_cast<std::size_t>(nobs));
    std::vector<std::string> prmNames(static_cast<std::size_t>(nprm));
    for (int entryObservation = 0; entryObservation < nobs; entryObservation++) {
        obsNames[entryObservation] = m_pObsGroup->GetObsPtr(entryObservation)->GetName();
    }

    // Save initial parameters
    std::vector<double> initialParams(static_cast<std::size_t>(nprm));
    m_pParamGroup->ReadParams(initialParams.data());

    // Change in the objective for each parameter, and accumulated change in each observation, between the parameter bounds
    std::vector<double> prmSum(static_cast<std::size_t>(nprm), 0.00);
    std::vector<double> obsSum(static_cast<std::size_t>(nobs), 0.00);
    std::vector<double> obsUpper(static_cast<std::size_t>(nobs));
    std::vector<double> obsLower(static_cast<std::size_t>(nobs));

    for (int entryParameter = 0; entryParameter < nprm; entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(entryParameter);
        prmNames[entryParameter] = pParam->GetName();

        // Evaluate at the upper bound, storing the computed observation values
        pParam->SetEstimatedValueTransformed(pParam->GetUpperBoundTransformed());
        const double Fupr = Execute();
        for (int entryObservation = 0; entryObservation < nobs; entryObservation++) {
            obsUpper[entryObservation] = m_pObsGroup->GetObsPtr(entryObservation)->GetComputedVal(true, true);
        }

        // Evaluate at the lower bound, storing the computed observation values
        pParam->SetEstimatedValueTransformed(pParam->GetLowerBoundTransformed());
        const double Flwr = Execute();
        for (int entryObservation = 0; entryObservation < nobs; entryObservation++) {
            obsLower[entryObservation] = m_pObsGroup->GetObsPtr(entryObservation)->GetComputedVal(true, true);
        }

        // Store the change in the objective function, and accumulate the changes in the observation values
        prmSum[entryParameter] = std::fabs(Fupr - Flwr);
        for (int entryObservation = 0; entryObservation < nobs; entryObservation++) {
            obsSum[entryObservation] += std::fabs(obsUpper[entryObservation] - obsLower[entryObservation]);
        }

        // Restore parameter values
        m_pParamGroup->WriteParams(initialParams.data());
    }

    // Perform parameter sensitivity checks
    for (int entryParameter = 0; entryParameter < nprm; entryParameter++) {
        if (prmSum[entryParameter] <= NEARLY_ZERO) {
            const std::string message = std::format("{} appears to be insensitive and has been set to a constant value", prmNames[entryParameter]);
            LogError(ERR_INS_PARM, message.c_str());
            m_pParamGroup->ExcludeParam(prmNames[entryParameter].c_str());
        }
    }

    // Perform observation sensitivity checks
    for (int entryObservation = 0; entryObservation < nobs; entryObservation++) {
        if (obsSum[entryObservation] <= NEARLY_ZERO) {
            const std::string message = std::format("{} appears to be insensitive and has been excluded from the calibration", obsNames[entryObservation]);
            LogError(ERR_INS_OBS, message.c_str());
            m_pObsGroup->ExcludeObs(obsNames[entryObservation].c_str());
        }
    }
}
