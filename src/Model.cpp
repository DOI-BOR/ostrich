// Include the header
#include "Model.h"

// Include C++ classes
#include <algorithm>                                                             // std::ranges::fill
#include <cmath>                                                                 // std::fabs
#include <cstdlib>                                                               // std::system, for the model and user scripts
#include <filesystem>                                                            // std::filesystem, for the model subdirectory
#include <format>                                                                // std::format
#include <fstream>                                                               // std::ifstream, for reading the cache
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
#include "IsoParse.h"                                                            // The isotherm internal models
#include "BoxCoxModel.h"
#include "Utility.h"
#include "WriteUtility.h"                                                        // WritePreciseNumber
#include "ReadUtility.h"                                                         // ConfigFile, Field, Trimmed, ToLower, Contains, IsYes and ReadFieldValue
#include "Exception.h"
#include "SuperMuseUtility.h"


namespace {

/**************************************************************************************************************************************************************
Constants
**************************************************************************************************************************************************************/

// Objective function categories passed to the PreserveModelOutput script
constexpr UnchangeableString kObjFuncBest = "best";                              // New best objective (single objective optimizers)
constexpr UnchangeableString kObjFuncBehavioral = "behavioral";                  // Below the threshold (behavioral samplers)
constexpr UnchangeableString kObjFuncNonBehavioral = "non-behavioral";           // Above the threshold (behavioral samplers)
constexpr UnchangeableString kObjFuncDominated = "dominated";                    // Dominated solution (multi-objective optimizers)
constexpr UnchangeableString kObjFuncNonDominated = "non-dominated";             // Non-dominated solution (multi-objective optimizers)
constexpr UnchangeableString kObjFuncOther = "other";                            // Any other run

// Text appended to shell commands so errors go to the same file as the output. Linux shells (bash, dash and csh) need "2>&1"; Windows does not use it.
#ifdef _WIN32
constexpr std::string_view kRedirectErrors = "";
#else
constexpr std::string_view kRedirectErrors = " 2>&1";
#endif

// Name of the model output file of the primary processor, which also serves as the cache of earlier evaluations
constexpr const char* kCacheFile = "OstModel0.txt";


/**************************************************************************************************************************************************************
IsCurrentDirectory()

Returns true if a model directory name means "run in the current directory". As in the original code, any name starting with '.' counts.
**************************************************************************************************************************************************************/
bool IsCurrentDirectory(const std::string& directory) {

    return directory.starts_with('.');
}

/**************************************************************************************************************************************************************
NextFileName()

Reads a file name starting at 'pos'. File names can contain spaces; they end at a tab, a ';', the end of the line, or a carriage return / line feed. On return
'pos' is positioned after the name (and after the ';' separator, if there is one). This is the same parsing as in Algorithm.cpp.
**************************************************************************************************************************************************************/
std::string NextFileName(std::string_view text, std::size_t& pos) {

    // Skip any whitespace and ';' separators in front of the name
    while (pos < text.size() && (IsWhitespace(text[pos]) || text[pos] == ';')) {
        pos++;
    }

    // The name continues through spaces, but stops at any other whitespace or at a ';'
    const std::size_t start = pos;
    while (pos < text.size() && (text[pos] == ' ' || !IsWhitespace(text[pos])) && text[pos] != ';') {
        pos++;
    }
    std::string name(text.substr(start, pos - start));

    // Trim trailing spaces (required for Linux compatibility)
    name.erase(name.find_last_not_of(' ') + 1);

    // Step past the ';' separator so the next read starts at the following name
    if (pos < text.size() && text[pos] == ';') {
        pos++;
    }
    return name;
}

/**************************************************************************************************************************************************************
CommandAfterToken()

Reads the executable or script named after the first word of a configuration line, for example the <path> in 'ModelExecutable  <path>'. The full path is
kept even when it contains spaces; such a path is wrapped in quotes so that it can be passed to the shell.
**************************************************************************************************************************************************************/
std::string CommandAfterToken(const std::string& line) {

    // Find the end of the first word (the setting name)
    const std::size_t tokenStart = line.find_first_not_of(" \t");
    std::size_t tokenEnd = std::string::npos;
    if (tokenStart != std::string::npos) {
        tokenEnd = line.find_first_of(kWhitespace, tokenStart);
    }

    // Stop if nothing follows the setting name on this line
    const bool bNothingFollows = (tokenEnd == std::string::npos) || (line[tokenEnd] == '\r') || (line[tokenEnd] == '\n');
    if (bNothingFollows) {
        LogError(ERR_FILE_IO, "Model() : Unexpected end of input");
        ExitProgram(1);
    }

    // Read the name, which may contain spaces
    std::size_t pos = tokenEnd;
    const std::string name = NextFileName(line, pos);

    // Wrap a name containing spaces in quotes, so the shell treats it as one word
    if (name.find(' ') != std::string::npos) {
        return "\"" + name + "\"";
    }
    return name;
}

/**************************************************************************************************************************************************************
Unquoted()

Returns a command without the quotes added by CommandAfterToken(), so it can be used as a file path.
**************************************************************************************************************************************************************/
std::string Unquoted(const std::string& command) {

    // Only a command that both starts and ends with a quote was wrapped
    const bool bQuoted = (command.size() >= 2) && command.starts_with('"') && command.ends_with('"');
    if (!bQuoted) {
        return command;
    }

    // Drop the two quotes and any whitespace just inside them
    return Trimmed(command.substr(1, command.size() - 2));
}

/**************************************************************************************************************************************************************
StageToDirectory()

Copies a model executable or script into the model subdirectory, replacing any earlier copy. A failed copy is ignored here, because the existence of the file
is checked separately by RequireFile().
**************************************************************************************************************************************************************/
void StageToDirectory(const std::string& command, const std::string& directory) {

    // The copy keeps the file's own name inside the subdirectory
    const std::filesystem::path source = Unquoted(command);
    const std::filesystem::path target = std::filesystem::path(directory) / source.filename();

    // Copy, ignoring any error
    std::error_code ignored;
    std::filesystem::copy_file(source, target, std::filesystem::copy_options::overwrite_existing, ignored);
}

/**************************************************************************************************************************************************************
RequireFile()

Stops the program if the executable or script named by the command does not exist. The description names the purpose of the file in the error message; an
empty description logs just the command, which is how the model executable check has always reported a missing file.
**************************************************************************************************************************************************************/
void RequireFile(const std::string& command, std::string_view description) {

    // Nothing to do if the file exists
    const std::string path = Unquoted(command);
    if (std::filesystem::exists(path)) {
        return;
    }

    // Report the missing file, then stop
    if (description.empty()) {
        // The model executable check logs only the command
        LogError(ERR_FILE_IO, command.c_str());
    }
    else {
        // Scripts are reported with their purpose and path
        const std::string message = std::format("File for {} (|{}|) not found", description, path);
        LogError(ERR_FILE_IO, message.c_str());
    }
    ExitProgram(1);
}

/**************************************************************************************************************************************************************
ProcessorRank()

Returns the MPI rank of this processor (0 for the primary processor).
**************************************************************************************************************************************************************/
int ProcessorRank() {

    // Ask MPI for the rank within the whole job
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    return rank;
}

/**************************************************************************************************************************************************************
class ModelDirectory

Moves into the model subdirectory when created, and back out to the project directory when it goes out of scope. Because the move back happens in the
destructor, it also happens on an early return. Nothing is done when the model runs in the current directory.

Usage:
    {
        const ModelDirectory directory(dirName);   // now inside the model subdirectory
        ...
    }                                              // back in the project directory
**************************************************************************************************************************************************************/
class ModelDirectory {
public:
    // Move into the directory, unless it is the current directory
    explicit ModelDirectory(const std::string& directory) : m_bMoved(!IsCurrentDirectory(directory)) {
        if (m_bMoved) {
            std::filesystem::current_path(directory);
        }
    }

    // Move back out, if the constructor moved in
    ~ModelDirectory() {
        if (m_bMoved) {
            std::filesystem::current_path("..");
        }
    }

    // A ModelDirectory cannot be copied, since only one object may move back out
    ModelDirectory(const ModelDirectory&) = delete;
    ModelDirectory& operator=(const ModelDirectory&) = delete;

private:
    bool m_bMoved;                                                               // true if the constructor moved into a subdirectory
};

} // namespace


/**************************************************************************************************************************************************************
OpenFileHandle()

Opens a file with the given C stdio mode (for example "a+"). The returned handle is empty if the file cannot be opened, and closes the file when it goes out
of scope.
**************************************************************************************************************************************************************/
Model::FileHandle Model::OpenFileHandle(const std::string& fileName, const char* mode) {

    return FileHandle(std::fopen(fileName.c_str(), mode));
}

/**************************************************************************************************************************************************************
WriteText()

Writes text to an open file. Nothing is written if the file is not open, so a writer does not crash when its output file cannot be created.
**************************************************************************************************************************************************************/
void Model::WriteText(std::FILE* pFile, std::string_view text) {

    // Skip files that could not be opened
    if (pFile == nullptr) {
        return;
    }

    // Write the characters as they are. A string_view is not null terminated, so fwrite() is used rather than fputs().
    std::fwrite(text.data(), sizeof(char), text.size(), pFile);
}


/**************************************************************************************************************************************************************
GetObjFuncStr()

Returns the name of the objective function.
**************************************************************************************************************************************************************/
UnchangeableString Model::GetObjFuncStr() {

    return m_pObjFunc->GetObjFuncStr();
}

/**************************************************************************************************************************************************************
PerformParameterCorrections()

Applies the parameter corrections, if the input file defines any.
**************************************************************************************************************************************************************/
void Model::PerformParameterCorrections() {

    if (m_pParameterCorrection) {
        m_pParameterCorrection->Execute();
    }
}

/**************************************************************************************************************************************************************
SaveBest()

Runs the user's PreserveBestModel script, in the model subdirectory of the given processor.
**************************************************************************************************************************************************************/
void Model::SaveBest(int id) {

    // Nothing to do unless a script was given
    if (!m_bSave) {
        return;
    }

    // The script runs in the processor's subdirectory (the prefix followed by the processor id), or in the current directory
    std::string directoryName = m_DirPrefix;
    if (!IsCurrentDirectory(m_DirPrefix)) {
        directoryName += std::to_string(id);
    }

    // Move there and run the script; ModelDirectory moves back out afterwards
    const ModelDirectory directory(directoryName);
    std::system(m_SaveCmd.c_str());
}

/**************************************************************************************************************************************************************
PreserveModel()

Preserves the output of the latest model run. This is called from inside the model subdirectory. There are two options:
   - a user-supplied script, which is passed the processor rank, trial number, run counter and objective function category
   - the built-in option, which copies the subdirectory to archive/<subdirectory>/run_<n> and then removes the input files from the copy
**************************************************************************************************************************************************************/
void Model::PreserveModel(int rank, int trial, int counter, IroncladString ofcat) {

    // Nothing to do unless preservation was requested
    if (!m_bPreserveModelOutput) {
        return;
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Option 1: run the user-supplied preservation script, sending its output to OstPreserveModelOut.txt
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    if (!m_PreserveCmd.empty()) {
        const std::string command =
            std::format("{} {} {} {} {} > OstPreserveModelOut.txt{}", m_PreserveCmd, rank, trial, counter, ofcat, kRedirectErrors);
        std::system(command.c_str());
        return;
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Option 2: built-in archive
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    // The archive folder sits in the project directory, one level above the model subdirectory
    const std::filesystem::path workerPath = std::filesystem::current_path();
    std::filesystem::path archivePath = workerPath.parent_path() / "archive";
    std::filesystem::create_directory(archivePath);

    // One folder per processor (for example archive/mod0)
    archivePath /= m_DirPrefix + std::to_string(rank);
    std::filesystem::create_directory(archivePath);

    // One folder per run; the counter is reduced by one to match the run numbers in the model output files
    archivePath /= "run_" + std::to_string(counter - 1);
    std::filesystem::create_directory(archivePath);

    // Copy everything in the subdirectory to the archive, then remove the input files from the archive copy
    // TODO: Add an exclude operation to prevent copying unnecessary files
    std::filesystem::copy(workerPath, archivePath, std::filesystem::copy_options::recursive);
    m_pFileCleanupList->Cleanup(archivePath);
}


/**************************************************************************************************************************************************************
 default CTOR

Reads the model settings from the Ostrich input file, prepares the model subdirectory, and creates the parameter and observation groups and the objective
function. Each step is a separate function below, called in the same order the settings were always read.
**************************************************************************************************************************************************************/
Model::Model() {

    // Let the error handler find this model
    RegisterModelPtr(this);

    // The cleanup list starts with the Ostrich executable, so it is never treated as a model file
#ifdef _WIN32
    m_pFileCleanupList = std::make_unique<FileList>("Ostrich.exe");
#else
    m_pFileCleanupList = std::make_unique<FileList>("Ostrich");
#endif

    // Read the input file into memory
    ConfigFile config(GetInFileName(), "Model::CTOR");

    // Check for the entries that have no reasonable defaults (each Find() stops the program if its entry is missing)
    config.Find("BeginFilePairs");
    config.Find("EndFilePairs");
    config.Rewind();
    config.Find("ModelExecutable");

    // Model directory, executable, and the files the model needs
    const std::string modelDir = ReadModelDirectory(config);
    ReadModelExecutable(config, modelDir);
    ReadFilePairs(config, modelDir);
    ReadExtraFiles(config, modelDir);
    ReadExtraDirs(config, modelDir);

    // Optional flags and scripts
    const bool bSuperMUSE = ReadSettings(config, modelDir);

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Box-Cox transformation of the observations, if any. A value that is not a number reads as zero, as atof() did.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    bool bBoxCox = false;
    double boxCoxValue = 1.00;
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("BoxCoxTransformation")) {
        // The value is either "extract" (computed from the data) or a number
        if (ToLower(Field(*line, 1)) == "extract") {
            // Compute the value from the observations
            boxCoxValue = ExtractBoxCoxValue();
        }
        else {
            // Read the value given in the input file
            boxCoxValue = 0.00;
            ReadFieldValue(*line, 1, boxCoxValue);
        }
        bBoxCox = true;
    }

    // SuperMUSE has finished reading its settings
    if (bSuperMUSE) {
        CleanSuperMUSE();
    }

    // Model databases, then the groups and the objective function
    ReadDatabases();
    CreateGroups(bBoxCox, boxCoxValue);

    // Surrogate models, if the surrogate-based approach is enabled
    if (m_bUseSurrogates) {
        m_pDecision = std::make_unique<DecisionModule>(this);
    }

    // Exclude insensitive parameters and observations, if requested (this runs the model)
    CheckGlobalSensitivity();

    // Parameter corrections, if the input file has a BeginParameterCorrection section
    config.Rewind();
    if (config.Check("BeginParameterCorrection")) {
        m_pParameterCorrection = std::make_unique<ParameterCorrection>(m_pParamGroup.get());
    }

    // Count the construction for the memory tracker
    IncCtorCount();
}

/**************************************************************************************************************************************************************
ReadModelDirectory()

Reads the ModelSubdir setting and creates the model directory of this processor, which is the subdirectory name followed by the processor rank (for example
"mod0"). Returns that directory, or "." when the model runs in the current directory. The name is also stored in the shared executable directory buffer.
**************************************************************************************************************************************************************/
std::string Model::ReadModelDirectory(ConfigFile& config) {

    // Both spellings of the setting are accepted
    config.Rewind();
    std::optional<std::string> subdirLine = config.Check("ModelSubdir");
    if (!subdirLine) {
        subdirLine = config.Check("ModelSubDir");
    }

    // Read the subdirectory name, which follows the 11 character setting name
    if (subdirLine) {
        // A line too short to hold a name after the setting is an error
        const std::string line = Trimmed(*subdirLine);
        if (line.size() < 12) {
            LogError(ERR_IN_PARSE, "Bad ModelSubdir");
            ExitProgram(1);
        }

        // The name is everything after the setting
        std::string subdir = Trimmed(std::string_view(line).substr(11));

        // Strip surrounding quotes, and any whitespace they enclosed
        if (subdir.starts_with('"')) {
            subdir.erase(0, 1);
        }
        if (subdir.ends_with('"')) {
            subdir.pop_back();
        }
        m_DirPrefix = Trimmed(subdir);
    }

    // The directory of this processor is the prefix followed by the processor rank; create it if needed
    std::string modelDir = ".";
    if (!IsCurrentDirectory(m_DirPrefix)) {
        modelDir = m_DirPrefix + std::to_string(ProcessorRank());
        std::error_code ignored;
        std::filesystem::create_directories(modelDir, ignored);
    }

    // Store the directory in the shared buffer read by the rest of Ostrich (GetExeDirName)
    UnmoveableString exeDirName = GetExeDirName();
    const std::size_t count = modelDir.copy(exeDirName, DEF_STR_SZ - 1);
    exeDirName[count] = '\0';
    return modelDir;
}

/**************************************************************************************************************************************************************
ReadModelExecutable()

Reads the ModelExecutable setting. An internal model (a function call such as "Isotherm()") is stored as it is. An external executable is copied to the model
directory, checked for existence, and has its output redirected to the Ostrich executable output file.
**************************************************************************************************************************************************************/
void Model::ReadModelExecutable(ConfigFile& config, const std::string& modelDir) {

    // Read the command, which may be a quoted path containing spaces
    config.Rewind();
    std::string command = CommandAfterToken(config.Find("ModelExecutable"));

    // An internal model is a function call and ends in "()"; it is used as it is
    m_InternalModel = command.ends_with("()");
    if (m_InternalModel) {
        m_ExecCmd = command;
        return;
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Add the executable's file name (without its path) to the cleanup list, so that Ostrich can clean up after itself. A quoted path keeps its closing quote
    in the file name, and the opening quote is restored, as the original code did. A command without a path is not added.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    const std::size_t lastSeparator = command.find_last_of("\\/");
    if (lastSeparator != std::string::npos && lastSeparator > 0) {
        // The file name follows the last path separator
        std::string fileName = command.substr(lastSeparator + 1);

        // Restore the opening quote of a quoted path
        if (command.starts_with('"')) {
            fileName.insert(0, 1, '"');
        }
        m_pFileCleanupList->Insert(fileName.c_str());
    }

    // Copy the executable to the model subdirectory, then make sure it exists
    if (!IsCurrentDirectory(modelDir)) {
        StageToDirectory(command, modelDir);
    }
    RequireFile(command, "");

    // Send the model's output (and, on Linux, its errors) to the Ostrich executable output file
    command += std::format(" > {}{}", GetOstExeOut(), kRedirectErrors);
    m_ExecCmd = command;
}

/**************************************************************************************************************************************************************
ReadFilePairs()

Reads the 'File Pairs': each line names a template file and the model input file that is written from it, separated by ';' (or a tab). File names may
contain spaces. When a model subdirectory is used, the model input files are written there.
**************************************************************************************************************************************************************/
void Model::ReadFilePairs(ConfigFile& config, const std::string& modelDir) {

    // Move to the start of the section
    config.Rewind();
    config.Find("BeginFilePairs");

    // Read each pair up to the end of the section
    for (std::string line = config.Next(); !Contains(line, "EndFilePairs"); line = config.Next()) {
        // Warn about a pair without a separator (the line is still read)
        if (!Contains(line, ";") && !Contains(line, "\t")) {
            LogError(ERR_FILE_IO, "Model::CTOR(): missing separator (;) in file pair.");
        }

        // Template file, then model input file
        std::size_t pos = 0;
        const std::string templateName = NextFileName(line, pos);
        std::string modelName = NextFileName(line, pos);

        // The model input file goes in the model subdirectory, if one is used
        if (!IsCurrentDirectory(modelDir)) {
            modelName = (std::filesystem::path(modelDir) / modelName).string();
        }

        // Add the pair to the list, which owns it
        NEW_PRINT("FilePair", 1);
        FilePair* pFilePair = new FilePair(templateName.c_str(), modelName.c_str());
        MEM_CHECK(pFilePair);
        AddFilePair(pFilePair);
    }
}

/**************************************************************************************************************************************************************
ReadExtraFiles()

Reads the optional BeginExtraFiles section. Each extra file is added to the cleanup list and, when a model subdirectory is used, copied into it.
**************************************************************************************************************************************************************/
void Model::ReadExtraFiles(ConfigFile& config, const std::string& modelDir) {

    // The section is optional
    config.Rewind();
    if (!config.Check("BeginExtraFiles")) {
        return;
    }

    // Make sure the end of the section exists, then return to its start
    config.Find("EndExtraFiles");
    config.Rewind();
    config.Find("BeginExtraFiles");

    // Handle each extra file
    for (std::string line = config.Next(); !Contains(line, "EndExtraFiles"); line = config.Next()) {
        // Read the file name and add it to the cleanup list
        std::size_t pos = 0;
        const std::string extraFile = NextFileName(line, pos);
        m_pFileCleanupList->Insert(extraFile.c_str());

        // Copy the file into the model subdirectory, replacing any earlier copy
        if (!IsCurrentDirectory(modelDir)) {
            const std::filesystem::path projectPath = std::filesystem::current_path();
            const std::filesystem::path sourcePath = projectPath / extraFile;
            const std::filesystem::path workerPath = projectPath / modelDir / extraFile;
            std::filesystem::copy_file(sourcePath, workerPath, std::filesystem::copy_options::overwrite_existing);
        }
    }
}

/**************************************************************************************************************************************************************
ReadExtraDirs()

Reads the optional BeginExtraDirs section. When a model subdirectory is used, each extra folder is copied into it (with its contents), and every file in the
folder is added to the cleanup list.
**************************************************************************************************************************************************************/
void Model::ReadExtraDirs(ConfigFile& config, const std::string& modelDir) {

    // The section is optional
    config.Rewind();
    if (!config.Check("BeginExtraDirs")) {
        return;
    }

    // Make sure the end of the section exists, then return to its start
    config.Find("EndExtraDirs");
    config.Rewind();
    config.Find("BeginExtraDirs");

    // Handle each extra folder
    for (std::string line = config.Next(); line != "EndExtraDirs"; line = config.Next()) {
        // Read the folder name
        std::size_t pos = 0;
        const std::string extraDir = NextFileName(line, pos);

        // Folders are only copied when a model subdirectory is used
        if (IsCurrentDirectory(modelDir)) {
            continue;
        }

        // Copy the folder and its contents into the model subdirectory
        const std::filesystem::path projectPath = std::filesystem::current_path();
        const std::filesystem::path sourcePath = projectPath / extraDir;
        const std::filesystem::path workerPath = projectPath / modelDir / extraDir;
        std::filesystem::create_directories(workerPath);
        std::filesystem::copy(sourcePath, workerPath, std::filesystem::copy_options::recursive | std::filesystem::copy_options::overwrite_existing);

        // Add every file in the folder to the cleanup list, as a path relative to the project directory
        for (const std::filesystem::directory_entry& entry : std::filesystem::recursive_directory_iterator(sourcePath)) {
            if (!entry.is_directory()) {
                const std::string relativePath = entry.path().lexically_relative(projectPath).string();
                m_pFileCleanupList->Insert(relativePath.c_str());
            }
        }
    }
}

/**************************************************************************************************************************************************************
ReadSettings()

Reads the optional flags and scripts of the main configuration section, in the order they were always read. Returns true if SuperMUSE was enabled, in which
case the caller must call CleanSuperMUSE() once the remaining settings are read.
**************************************************************************************************************************************************************/
bool Model::ReadSettings(ConfigFile& config, const std::string& modelDir) {

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    DisklessModel: run an internal model without writing files
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("DisklessModel")) {
        m_bDiskless = IsYes(*line);
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    PreserveBestModel <script>: a script run whenever a new 'best' solution is found
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("PreserveBestModel")) {
        // Read the script, copy it to the model subdirectory, and make sure it exists
        const std::string script = CommandAfterToken(*line);
        if (!IsCurrentDirectory(modelDir)) {
            StageToDirectory(script, modelDir);
        }
        RequireFile(script, "saving best solution");

        // The script's output goes to OstSaveOut.txt
        m_bSave = true;
        m_SaveCmd = std::format("{} > OstSaveOut.txt{}", script, kRedirectErrors);
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    ObjectiveFunction: the default is WSSE. The name only needs to contain the keyword.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("ObjectiveFunction")) {
        const std::string name = ToLower(Field(*line, 1));
        if (Contains(name, "user")) { m_ObjFuncId = OBJ_FUNC_USER; }             // User-defined, read from the model output
        else if (Contains(name, "sawe")) { m_ObjFuncId = OBJ_FUNC_SAWE; }        // Sum of absolute weighted errors
        else if (Contains(name, "wsse")) { m_ObjFuncId = OBJ_FUNC_WSSE; }        // Weighted sum of squared errors
        else if (Contains(name, "pato")) { m_ObjFuncId = OBJ_FUNC_PATO; }        // Pump-and-treat optimization
        else if (Contains(name, "gcop")) { m_ObjFuncId = OBJ_FUNC_GCOP; }        // General constrained optimization
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    CheckSensitivities and SurrogateApproach flags
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    // Exclude parameters and observations that never change (see CheckGlobalSensitivity)
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("CheckSensitivities")) {
        m_bCheckGlobalSens = IsYes(*line);
    }

    // Use surrogate models alongside the complex model (see DecisionModule)
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SurrogateApproach")) {
        m_bUseSurrogates = IsYes(*line);
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    SuperMUSE: the SuperMUSE class reads its own section of the input file, through a FILE*
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    bool bSuperMUSE = false;
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SuperMUSE")) {
        if (IsYes(*line)) {
            // Open the input file for SuperMUSE; the handle closes it when this block ends
            FileHandle inFile = OpenFileHandle(GetInFileName(), "r");
            if (!inFile) {
                FileOpenFailure("Model::CTOR", GetInFileName());
            }

            // Turn SuperMUSE on and let it read its settings
            EnableSuperMUSE();
            InitSuperMUSE(inFile.get(), this);
            bSuperMUSE = true;
        }
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    PreserveModelOutput: "yes" for the built-in archive, "no", or the name of a preservation script. Only applies if a model subdirectory is used.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("PreserveModelOutput")) {
        const std::string setting = ToLower(Trimmed(Field(*line, 1)));
        if (setting == "yes") {
            // Use the built-in archive
            m_bPreserveModelOutput = true;
        }
        else if (setting == "no") {
            // Do not preserve anything
            m_bPreserveModelOutput = false;
        }
        else {
            // A preservation script: copy it to the model subdirectory and make sure it exists
            const std::string script = CommandAfterToken(*line);
            if (!IsCurrentDirectory(modelDir)) {
                StageToDirectory(script, modelDir);
            }
            RequireFile(script, "preserving model output");

            // Use the script instead of the built-in archive
            m_bPreserveModelOutput = true;
            m_PreserveCmd = script;
        }
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    OstrichWarmStart: resume an aborted or interrupted run from its preserved OstModel0.txt file
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("OstrichWarmStart")) {
        if (IsYes(*line)) {
            // Tell the user, then restore the random seed so the search continues where it stopped
            std::cout << "Warm Start has been activated\n";
            std::cout << "Ostrich will resume a pervious search.\n";
            m_bWarmStart = true;
            RestoreRandomSeed();
        }
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    OstrichCaching: before running the model, look for the same parameters in OstModel0.txt and reuse that result
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("OstrichCaching")) {
        m_bCaching = IsYes(*line);
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    NumDigitsOfPrecision: digits written for each value, between 1 and 32
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("NumDigitsOfPrecision")) {
        // A missing value keeps the default of 6
        ReadFieldValue(*line, 1, m_Precision);

        // An out-of-range value is reported and replaced by the default
        if ((m_Precision < 1) || (m_Precision > 32)) {
            LogError(ERR_FILE_IO, "Invalid precision setting - defaulting to 6 digits.");
            m_Precision = 6;
        }
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    TelescopingStrategy: an unrecognized name leaves telescoping off
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("TelescopingStrategy")) {
        const std::string strategy = ToLower(Field(*line, 1));
        if (strategy == "convex-power") { m_Telescope = TSCOPE_PVEX; }           // Convex, power function
        else if (strategy == "convex") { m_Telescope = TSCOPE_CVEX; }            // Convex
        else if (strategy == "linear") { m_Telescope = TSCOPE_LINR; }            // Linear
        else if (strategy == "concave") { m_Telescope = TSCOPE_CAVE; }           // Concave
        else if (strategy == "delayed-concave") { m_Telescope = TSCOPE_DCVE; }   // Concave, delayed
    }

    return bSuperMUSE;
}

/**************************************************************************************************************************************************************
ReadDatabases()

Reads the database conversion settings. An Access database is used if the input file configures one, otherwise a NetCDF database if configured.
**************************************************************************************************************************************************************/
void Model::ReadDatabases() {

    // Create both converters; each reads its own settings from the input file.
    // The converters that end up unused are not deleted; see m_DbaseList in Model.h for why.
    DatabaseABC* accessDbase = new AccessConverter();
    DatabaseABC* netcdfDbase = new NetCDFConverter();
    MEM_CHECK(accessDbase);
    MEM_CHECK(netcdfDbase);

    // Use the first converter that is configured
    if (accessDbase->ReadFromFile()) {
        // Microsoft Access database
        NEW_PRINT("AccessConverter", 1);
        AddDatabase(accessDbase);
    }
    else if (netcdfDbase->ReadFromFile()) {
        // NetCDF database
        NEW_PRINT("NetCDFConverter", 1);
        AddDatabase(netcdfDbase);
    }
}

/**************************************************************************************************************************************************************
CreateGroups()

Creates the parameter group, the observation group (only the WSSE and SAWE objectives use observations) and the objective function.
**************************************************************************************************************************************************************/
void Model::CreateGroups(bool bBoxCox, double boxCoxValue) {

    // Parameters, checked against their bounds
    NEW_PRINT("ParameterGroup", 1);
    m_pParamGroup = std::make_unique<ParameterGroup>(true);
    m_pParamGroup->CheckBounds();

    // Observations, for the objectives that use them
    if ((m_ObjFuncId == OBJ_FUNC_WSSE) || (m_ObjFuncId == OBJ_FUNC_SAWE)) {
        NEW_PRINT("ObservationGroup", 1);
        m_pObsGroup = std::make_unique<ObservationGroup>();
    }

    // The objective function selected by the ObjectiveFunction setting
    switch (m_ObjFuncId) {
    case OBJ_FUNC_WSSE:
        // Weighted sum of squared errors, optionally with a Box-Cox transformation
        NEW_PRINT("WSSE", 1);
        m_pObjFunc = std::make_unique<WSSE>(m_pObsGroup.get(), bBoxCox, boxCoxValue);
        break;
    case OBJ_FUNC_SAWE:
        // Sum of absolute weighted errors
        NEW_PRINT("SAWE", 1);
        m_pObjFunc = std::make_unique<SAWE>(m_pObsGroup.get());
        break;
    case OBJ_FUNC_PATO:
        // Pump-and-treat optimization
        NEW_PRINT("PATO", 1);
        m_pObjFunc = std::make_unique<PATO>(m_pParamGroup.get());
        break;
    case OBJ_FUNC_GCOP:
        // General constrained optimization
        NEW_PRINT("GCOP", 1);
        m_pObjFunc = std::make_unique<GCOP>(m_pParamGroup.get());
        break;
    default:
        // User-defined objective, read from the model's output
        NEW_PRINT("USER", 1);
        m_pObjFunc = std::make_unique<UserObjFunc>(GetOstExeOut());
        break;
    }

    // Asking for the number of objectives (with no output array) tells whether this is a multi-objective problem
    const int numberOfObjectives = m_pObjFunc->CalcMultiObjFunc(nullptr, -1);
    m_bMultiObjProblem = (numberOfObjectives > 1);
}

/**************************************************************************************************************************************************************
 DTOR
**************************************************************************************************************************************************************/
Model::~Model() {

    DBG_PRINT("Model::DTOR");
    Destroy();
}

/**************************************************************************************************************************************************************
Destroy()

Frees up memory and cleans up the model subdirectory. Safe to call more than once: the second call finds everything already released.
**************************************************************************************************************************************************************/
void Model::Destroy() {

    // Release the owned groups and lists, in the order they were originally freed
    m_pObsGroup.reset();
    m_pParamGroup.reset();
    m_pParameterCorrection.reset();
    m_pObjFunc.reset();
    m_FileList.reset();
    m_DbaseList = nullptr;                                                       // Not owned; see Model.h

    // Forget the commands and the latest results
    m_ExecCmd.clear();
    m_SaveCmd.clear();
    m_PreserveCmd.clear();
    m_CurMultiObjF.clear();
    m_bSave = false;

    // Release the surrogate manager last, as the original code did
    m_pDecision.reset();

    // The remaining steps only run once, the first time Destroy() is called
    if (!m_pFileCleanupList) {
        return;
    }

    // Remove the model files from the model subdirectory. Nothing is removed when the model runs in the current directory.
    const std::filesystem::path directory = GetExeDirName();
    if (directory != std::filesystem::path(".")) {
        m_pFileCleanupList->Cleanup(directory);
    }
    m_pFileCleanupList.reset();

    // Release the data kept by the diskless internal models (a null argument frees it)
    DisklessIsotherm(nullptr, nullptr);
    DisklessMcCammon(nullptr, nullptr);

    // Count the destruction for the memory tracker
    IncDtorCount();
}

/**************************************************************************************************************************************************************
GetObjFuncPtr()

Returns a pointer to the objective function. The model keeps ownership.
**************************************************************************************************************************************************************/
ObjectiveFunction* Model::GetObjFuncPtr() {

    return m_pObjFunc.get();
}

/**************************************************************************************************************************************************************
GetObsGroupPtr()

Returns the observation group pointer (null when the objective function does not use observations). The model keeps ownership.
**************************************************************************************************************************************************************/
ObservationGroup* Model::GetObsGroupPtr() {

    return m_pObsGroup.get();
}

/**************************************************************************************************************************************************************
GetParamGroupPtr()

Returns the parameter group pointer. The model keeps ownership.
**************************************************************************************************************************************************************/
ParameterGroup* Model::GetParamGroupPtr() {

    return m_pParamGroup.get();
}

/**************************************************************************************************************************************************************
GetCounter()

Returns the number of times the model has been executed.
**************************************************************************************************************************************************************/
int Model::GetCounter() {

    return m_Counter;
}

/**************************************************************************************************************************************************************
SetCounter()

Sets the number of model executions. Setting the counter to zero restarts the OstModel file, whose heading is then written again.
**************************************************************************************************************************************************************/
void Model::SetCounter(int count) {

    m_Counter = count;
    m_firstCall = (m_Counter == 0);
}

/**************************************************************************************************************************************************************
AddFilePair()

Adds a file pair to the end of the model's file pair list. The list takes ownership of the pair.
**************************************************************************************************************************************************************/
void Model::AddFilePair(FilePair* pFilePair) {

    // The first pair becomes the head of the list; later pairs are appended to it
    if (!m_FileList) {
        m_FileList.reset(pFilePair);
    }
    else {
        m_FileList->InsertPair(pFilePair);
    }
}

/**************************************************************************************************************************************************************
AddDatabase()

Adds a database conversion to the end of the list. The list does not take ownership; see m_DbaseList in Model.h.
**************************************************************************************************************************************************************/
void Model::AddDatabase(DatabaseABC* pDbase) {

    // The first database becomes the head of the list; later ones are appended to it
    if (m_DbaseList == nullptr) {
        m_DbaseList = pDbase;
    }
    else {
        m_DbaseList->InsertDbase(pDbase);
    }
}

/**************************************************************************************************************************************************************
SubstituteParameters()

Writes the current parameter values into each model input file, using its template file. Called from the project directory, since the file pairs hold the
paths of the model input files relative to it.
**************************************************************************************************************************************************************/
void Model::SubstituteParameters() {

    // Walk the linked list of file pairs
    for (FilePair* pPair = m_FileList.get(); pPair != nullptr; pPair = pPair->GetNext()) {
        m_pParamGroup->SubIntoFile(pPair->GetPipe());
    }
}

/**************************************************************************************************************************************************************
ReadDatabaseResponses()

Converts the responses stored in the model output databases to text files, so the observations can be read from them. Called from the model subdirectory.
**************************************************************************************************************************************************************/
void Model::ReadDatabaseResponses() {

    // First remove the text files of the previous run, from every database
    for (DatabaseABC* pDbase = m_DbaseList; pDbase != nullptr; pDbase = pDbase->GetNext()) {
        pDbase->DeleteASCIIFile();
    }

    // Then write the new responses
    for (DatabaseABC* pDbase = m_DbaseList; pDbase != nullptr; pDbase = pDbase->GetNext()) {
        pDbase->ReadResponse();
    }
}

/**************************************************************************************************************************************************************
RunInternalModel()

Calls the internal model named by the ModelExecutable setting. An unknown name stops the program.
**************************************************************************************************************************************************************/
void Model::RunInternalModel() {

    // Isotherm models; most of them can run without writing files (diskless)
    if (m_ExecCmd == "Isotherm()") {
        Isotherm(m_bDiskless);                                                   // Standard isotherm
    }
    else if (m_ExecCmd == "Orear()") {
        Orear();                                                                 // Orear solution method
    }
    else if (m_ExecCmd == "McCammon()") {
        McCammon(m_bDiskless);                                                   // McCammon solution method
    }
    else if (m_ExecCmd == "Kinniburgh()") {
        Kinniburgh(m_bDiskless);                                                 // Kinniburgh solution method
    }
    else if (m_ExecCmd == "AdvancedKinniburgh()") {
        AdvancedKinniburgh();                                                    // Advanced Kinniburgh solution method
    }
    // The Box-Cox model
    else if (m_ExecCmd == "BoxCox()") {
        BoxCoxModel();
    }
    // Anything else is an error in the input file
    else {
        LogError(ERR_BAD_ARGS, "Unknown internal model");
        ExitProgram(1);
    }
}

/**************************************************************************************************************************************************************
Execute()

Executes the model (or surrogate) and returns the objective function value.
**************************************************************************************************************************************************************/
double Model::Execute() {

    // Choose how to evaluate: diskless internal model (after the first run), the complex model, or the surrogate manager
    double objective = 0.0;
    if (m_bDiskless && m_InternalModel && (m_Counter > 0)) {
        // The first run writes files; later runs of a diskless internal model do not
        objective = DisklessExecute();
    }
    else if (!m_bUseSurrogates) {
        // The complex model, without a bounds penalty
        objective = StdExecute(0.00);
    }
    else {
        // The surrogate manager decides which model to run
        objective = m_pDecision->Execute();
    }

    // If desired, update the log of residuals
    WriteIterationResiduals();
    return objective;
}

/**************************************************************************************************************************************************************
Execute()

Executes the model and returns its objective function values in pF, which must hold nObj values.
**************************************************************************************************************************************************************/
void Model::Execute(double* pF, int nObj) {

    // Start every objective at a very large value, in case the run is skipped
    const std::span<double> objectives(pF, static_cast<std::size_t>(nObj));
    std::ranges::fill(objectives, NEARLY_HUGE);

    // Exit early if the user has requested program termination
    if (IsQuit()) {
        return;
    }

    // Count the run, then write the parameter values into the model input files
    const int rank = ProcessorRank();
    const std::string dirName = GetExeDirName();
    m_Counter++;
    SubstituteParameters();

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Run the model in its subdirectory and compute the objectives
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    {
        // Move into the model subdirectory; ModelDirectory moves back out at the end of this block
        const ModelDirectory directory(dirName);

        // Write the parameter values into the model input databases
        if (m_DbaseList != nullptr) {
            m_pParamGroup->SubIntoDbase(m_DbaseList);
        }

        // Run the model, then read its responses and observations
        std::system(m_ExecCmd.c_str());
        ReadDatabaseResponses();
        if (m_pObsGroup) {
            m_pObsGroup->ExtractVals();
        }

        // Compute the objectives into pF
        m_pObjFunc->CalcMultiObjFunc(pF, nObj);
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Categorize the run and preserve its output
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    // The category is decided in the project directory, where the model output file is kept
    UnchangeableString category = GetObjFuncCategory(pF, nObj);

    // The output is preserved from inside the model subdirectory
    {
        const ModelDirectory directory(dirName);
        PreserveModel(rank, GetTrialNumber(), m_Counter, category);
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Record the results. The first objective is reported as the objective; the others are written as augmented responses.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    m_CurObjFuncVal = pF[0];
    m_CurMultiObjF.assign(objectives.begin(), objectives.end());                 // Kept for Write()
    Write(m_CurObjFuncVal);
}

/**************************************************************************************************************************************************************
DisklessExecute()

Executes an internal model without using I/O. Returns zero for a model that has no diskless version.
**************************************************************************************************************************************************************/
double Model::DisklessExecute() {

    // Count the run
    m_Counter++;

    // Pass the parameters to the internal model, which stores its results in the observations
    if (m_ExecCmd == "Isotherm()") {
        DisklessIsotherm(m_pParamGroup.get(), m_pObsGroup.get());                // Standard isotherm
    }
    else if (m_ExecCmd == "McCammon()") {
        DisklessMcCammon(m_pParamGroup.get(), m_pObsGroup.get());                // McCammon solution method
    }
    else if (m_ExecCmd == "Kinniburgh()") {
        DisklessKinniburgh(m_pParamGroup.get(), m_pObsGroup.get());              // Kinniburgh solution method
    }
    else {
        // The other internal models have no diskless version
        return 0.00;
    }

    // Compute the objective function from the observations
    m_CurObjFuncVal = m_pObjFunc->CalcObjFunc();
    return m_CurObjFuncVal;
}

/**************************************************************************************************************************************************************
Execute()

Executes the model and returns the objective function value, with a penalty for violating the parameter bounds (viol).

NOT compatible with the surrogate-based approach.
**************************************************************************************************************************************************************/
double Model::Execute(double viol) {

    return StdExecute(viol);
}

/**************************************************************************************************************************************************************
GetObjFuncCategory()

Determines the objective function category passed to the PreserveModelOutput script. The category depends on the kind of algorithm being run:
   - single objective optimizers: "best" for an improvement (or the first run), otherwise "other"
   - behavioral samplers: "behavioral" if below the threshold, otherwise "non-behavioral"
   - multi-objective optimizers: "non-dominated" (or the first run), otherwise "dominated"
   - everything else: "other"
**************************************************************************************************************************************************************/
UnchangeableString Model::GetObjFuncCategory(double* pF, int nObj) {

    // The first run is always the best (or non-dominated) so far
    const bool bFirstRun = (m_Counter <= 1);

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
        // Compare with the best objective recorded so far
        if (bFirstRun || (pF[0] < GetBestObjFunc(m_pParamGroup->GetNumParams()))) {
            return kObjFuncBest;
        }
        return kObjFuncOther;

    // Rejection samplers
    case RJSMP_PROGRAM:
    case METRO_PROGRAM:
        return kObjFuncOther;

    // Behavioral samplers
    case GLUE_PROGRAM:
    case DDSAU_PROGRAM:
        // Compare with the behavioral threshold
        if (pF[0] < GetObjFuncThreshold()) {
            return kObjFuncBehavioral;
        }
        return kObjFuncNonBehavioral;

    // Multi-objective optimizers
    case SMOOTH_PROGRAM:
    case PADDS_PROGRAM:
    case PARA_PADDS_PROGRAM:
        // Compare with the non-dominated solutions found so far
        if (bFirstRun || IsNonDominated(pF, nObj)) {
            return kObjFuncNonDominated;
        }
        return kObjFuncDominated;

    // Miscellaneous programs
    default:
        return kObjFuncOther;
    }
}

/**************************************************************************************************************************************************************
Bookkeep()

Performs bookkeeping operations related to parallel execution.
   if bFinal == true, the iteration is complete, so the evaluation counts of all processors are added up on the primary processor
   if bFinal == false, the iteration is in progress, so only the surrogate information is shared between processors
**************************************************************************************************************************************************************/
void Model::Bookkeep(bool bFinal) {

    // Nothing to share in a serial run
    const int rank = ProcessorRank();
    int numberOfProcessors = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfProcessors);
    if (numberOfProcessors == 1) {
        return;
    }

    // Share the surrogate model information
    if (m_bUseSurrogates) {
        m_pDecision->Bookkeep(bFinal);
    }

    // At the end of an iteration, each secondary processor broadcasts its count, and the primary processor adds them up
    if (bFinal) {
        for (int sender = 1; sender < numberOfProcessors; sender++) {
            // Every processor takes part in the broadcast; only the sender's own count is sent
            int count = m_Counter;
            MPI_Bcast(&count, 1, MPI_INT, sender, MPI_COMM_WORLD);

            // Only the primary processor keeps the total
            if (rank == 0) {
                m_Counter += count;
            }
        }
    }
}

/**************************************************************************************************************************************************************
StdExecute()

Executes the standard (complex) model and returns the objective function value, with a penalty for violating the parameter bounds (viol). If caching is
enabled and these parameters were already evaluated, the earlier result is reused instead of running the model.
**************************************************************************************************************************************************************/
double Model::StdExecute(double viol) {

    // Exit early if the user has requested program termination
    if (IsQuit()) {
        return NEARLY_HUGE;
    }

    // Count the run
    const int rank = ProcessorRank();
    const std::string dirName = GetExeDirName();
    m_Counter++;

    // Adjust geometries to conform to topology rules (false means the topology could not be fixed)
    if (!m_pParamGroup->FixGeometry()) {
        LogError(ERR_MODL_EXE, "Could not correct model topology");
    }

    // Write the parameter values into the model input files
    SubstituteParameters();

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Reuse an earlier result, if caching is enabled and one is found. The cache is read from the project directory, where OstModel0.txt is kept.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    double objective = 0.0;
    const bool bCached = m_bCaching && CheckCache(&objective);
    if (bCached) {
        m_NumCacheHits++;
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Otherwise run the model in its subdirectory
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    if (!bCached) {
        // Move into the model subdirectory; ModelDirectory moves back out at the end of this block
        const ModelDirectory directory(dirName);

        // Write the parameter values into the model input databases
        if (m_DbaseList != nullptr) {
            m_pParamGroup->SubIntoDbase(m_DbaseList);
        }

        // Run the internal model, or the external model through the shell
        if (m_InternalModel) {
            RunInternalModel();
        }
        else {
            std::system(m_ExecCmd.c_str());
        }

        // Read the model's responses and observations
        ReadDatabaseResponses();
        if (m_pObsGroup) {
            m_pObsGroup->ExtractVals();
        }

        // Compute the objective, adding the penalty for violating the parameter bounds
        objective = m_pObjFunc->CalcObjFunc();
        objective += viol * MyMax(1.00, objective);

        // Categorize the run, then preserve its output if requested
        UnchangeableString category = GetObjFuncCategory(&objective, 1);
        PreserveModel(rank, GetTrialNumber(), m_Counter, category);
    }

    // Record the result in the model output file
    Write(objective);
    m_CurObjFuncVal = objective;
    return objective;
}

/**************************************************************************************************************************************************************
CheckCache()

Looks for the current parameters in OstModel0.txt. Each row of that file holds the run number, the objective function value, then the parameter values.
If a row matches the current parameters, its objective function value is stored in val and true is returned. Otherwise false is returned and val is
unchanged. Rows that are not numbers (the heading) are skipped.
**************************************************************************************************************************************************************/
bool Model::CheckCache(double* val) {

    // There is nothing to compare without parameters
    ParameterGroup* pGroup = GetParamGroupPtr();
    if (pGroup == nullptr) {
        return false;
    }
    const int numberOfParameters = pGroup->GetNumParams();

    // No cache file means no earlier results
    std::ifstream cacheFile(kCacheFile);
    if (!cacheFile) {
        return false;
    }

    // Check each row of the file
    for (std::string line; std::getline(cacheFile, line);) {
        // A row needs the run number, the objective, and a value for each parameter
        const std::vector<std::string> fields = SplitTokens(line);
        const std::size_t requiredFields = static_cast<std::size_t>(numberOfParameters) + 2;
        if (fields.size() < requiredFields) {
            continue;
        }

        // The objective is the second field; a row without a number there is the heading
        const std::optional<double> storedObjective = ParseDouble(fields[1]);
        if (!storedObjective) {
            continue;
        }

        // Compare each stored parameter (from the third field on) with its current value
        bool bMatch = true;
        for (int entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
            ParameterABC* pParam = pGroup->GetParamPtr(entryParameter);
            const std::optional<double> storedValue = ParseDouble(fields[entryParameter + 2]);

            // The stored value is converted the same way an input value is, then compared within a small tolerance
            const bool bSameValue = storedValue.has_value() &&
                                    (std::fabs(pParam->ConvertInVal(*storedValue) - pParam->GetEstimatedValueTransformed()) <= 1E-10);
            if (!bSameValue) {
                bMatch = false;
                break;
            }
        }

        // Use the first matching row
        if (bMatch) {
            *val = *storedObjective;
            return true;
        }
    }
    return false;
}

/**************************************************************************************************************************************************************
GatherTask()

Reads the output files of a SuperMUSE task (stored in the pDir directory) and computes the associated objective function.
**************************************************************************************************************************************************************/
double Model::GatherTask(char* pDir) {

    // Count the run
    m_Counter++;

    // Read the observations in the task directory, compute the objective, then move back out
    std::filesystem::current_path(pDir);
    if (m_pObsGroup) {
        m_pObsGroup->ExtractVals();
    }
    const double objective = m_pObjFunc->CalcObjFunc();
    std::filesystem::current_path("..");

    // Record the result in the model output file
    Write(objective);
    m_CurObjFuncVal = objective;
    return objective;
}

/**************************************************************************************************************************************************************
Write()

Appends the parameter and objective function values of the latest run to the model output file of this processor (OstModel<rank>.txt). The first call
starts a new file (unless warm starting, which continues the existing one) and writes the column headings.
**************************************************************************************************************************************************************/
void Model::Write(double objFuncVal) {

    // The objective function's response variables, if it has any, are written as extra columns
    ResponseVarGroup* pRespVarGroup = nullptr;
    if (m_pObjFunc) {
        pRespVarGroup = static_cast<ResponseVarGroup*>(m_pObjFunc->GetResponseVarGroup());
    }
    const std::string fileName = std::format("OstModel{}.txt", ProcessorRank());

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    First call: start a new file and write the column headings
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    if (m_firstCall) {
        // Remove the file of an earlier run, unless warm starting
        if (!m_bWarmStart && std::filesystem::exists(fileName)) {
            // Stop if the old file cannot be removed, since the new results would be mixed into it
            std::error_code error;
            if (!std::filesystem::remove(fileName, error)) {
                LogError(ERR_FILE_IO, "Write(): Couldn't delete OstModel.txt file");
                ExitProgram(1);
            }
        }
        m_firstCall = false;

        // Open the file; the handle closes it at the end of this block
        FileHandle headingFile = OpenFileHandle(fileName, "a+");
        if (!headingFile) {
            LogError(ERR_FILE_IO, "Write(): Couldn't open OstModel.txt file");
            ExitProgram(1);
        }

        // Run number and objective (multi-objective runs report their objectives as response columns instead)
        WriteText(headingFile.get(), m_bMultiObjProblem ? "Run   " : "Run   obj.function   ");

        // Headings of the observation and response variable columns, for the groups that exist
        if (m_pObsGroup) {
            m_pObsGroup->Write(headingFile.get(), WRITE_BNR, nullptr);
        }
        if (pRespVarGroup != nullptr) {
            pRespVarGroup->Write(headingFile.get(), WRITE_BNR);
        }

        // Headings of the parameter columns end the line
        m_pParamGroup->Write(headingFile.get(), WRITE_BNR);
        WriteText(headingFile.get(), "\n");
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Every call: write the row of this run. A FILE* is used because the groups write their values through one.
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    FileHandle outputFile = OpenFileHandle(fileName, "a+");
    if (!outputFile) {
        return;
    }

    // Run number, then the objective of a single-objective problem (with the configured digits of precision)
    WriteText(outputFile.get(), std::format("{:<4}  ", m_Counter));
    if (!m_bMultiObjProblem) {
        WritePreciseNumber(outputFile.get(), objFuncVal);
        WriteText(outputFile.get(), "  ");
    }

    // Observation values (with the objectives of a multi-objective run, if there are any), response variables, then parameters
    double* pMultiObjectives = m_CurMultiObjF.empty() ? nullptr : m_CurMultiObjF.data();
    if (m_pObsGroup) {
        m_pObsGroup->Write(outputFile.get(), WRITE_SCI, pMultiObjectives);
    }
    if (pRespVarGroup != nullptr) {
        pRespVarGroup->Write(outputFile.get(), WRITE_SCI);
    }

    // The parameter values end the line
    m_pParamGroup->Write(outputFile.get(), WRITE_SCI);
    WriteText(outputFile.get(), "\n");
}

/**************************************************************************************************************************************************************
WriteMetrics()

Writes the model's metrics (evaluation count, telescoping strategy, cache hits and parameter corrections) to the given file.
**************************************************************************************************************************************************************/
void Model::WriteMetrics(std::FILE* pFile) {

    // The surrogate manager reports its own metrics
    if (m_bUseSurrogates) {
        m_pDecision->WriteMetrics(pFile);
        return;
    }

    // Name of the telescoping strategy, as it is spelled in the input file
    std::string_view strategy = "none";
    switch (m_Telescope) {
    case TSCOPE_PVEX: strategy = "convex-power"; break;                          // Convex, power function
    case TSCOPE_CVEX: strategy = "convex"; break;                                // Convex
    case TSCOPE_LINR: strategy = "linear"; break;                                // Linear
    case TSCOPE_CAVE: strategy = "concave"; break;                               // Concave
    case TSCOPE_DCVE: strategy = "delayed-concave"; break;                       // Concave, delayed
    default: break;                                                              // Telescoping is off: "none"
    }

    // Evaluation count, strategy, and cache hits (only when caching is on)
    std::string text = std::format("Total Evals             : {}\n", m_Counter);
    text += std::format("Telescoping Strategy    : {}\n", strategy);
    if (m_bCaching) {
        text += std::format("Cache Hits              : {}\n", m_NumCacheHits);
    }
    WriteText(pFile, text);

    // Parameter correction metrics, if corrections are used
    if (m_pParameterCorrection) {
        m_pParameterCorrection->WriteMetrics(pFile);
    }
}

/**************************************************************************************************************************************************************
CheckGlobalSensitivity()

Checks that each observation is sensitive to at least one parameter over the range of possible parameter values. If an observation is not sensitive to any
parameters, a warning will be reported and the observation will be ignored in the calibration.

Also checks the sensitivity of each parameter. If a given parameter does not affect the objective function over the entire parameter range, a warning will
be reported and the parameter will be ignored in the calibration.

Each parameter is moved to its upper and then its lower bound (the others keep their initial values), and the model is run at both.
**************************************************************************************************************************************************************/
void Model::CheckGlobalSensitivity() {

    // Only runs when requested, and when there are parameters and observations to check
    if (!m_pObsGroup || !m_pParamGroup || !m_bCheckGlobalSens) {
        return;
    }
    const std::size_t numberOfObservations = static_cast<std::size_t>(m_pObsGroup->GetNumObs());
    const std::size_t numberOfParameters = static_cast<std::size_t>(m_pParamGroup->GetNumParams());

    // Names are copied, because excluding a parameter or observation may release the object that holds its name
    std::vector<std::string> observationNames(numberOfObservations);
    std::vector<std::string> parameterNames(numberOfParameters);
    for (std::size_t entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
        observationNames[entryObservation] = m_pObsGroup->GetObsPtr(static_cast<int>(entryObservation))->GetName();
    }

    // Save the initial parameters, to restore them after each test
    std::vector<double> initialParameters(numberOfParameters);
    m_pParamGroup->ReadParams(initialParameters.data());

    // Change in the objective caused by each parameter, and total change in each observation over all parameters
    std::vector<double> objectiveChange(numberOfParameters, 0.00);
    std::vector<double> observationChange(numberOfObservations, 0.00);

    // Computed observation values at the upper and lower bound of the parameter being tested
    std::vector<double> observationsAtUpper(numberOfObservations);
    std::vector<double> observationsAtLower(numberOfObservations);

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Run the model with each parameter at its upper and lower bounds
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    for (std::size_t entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        ParameterABC* pParam = m_pParamGroup->GetParamPtr(static_cast<int>(entryParameter));
        parameterNames[entryParameter] = pParam->GetName();

        // Upper bound: run the model and store the computed observations
        pParam->SetEstimatedValueTransformed(pParam->GetUpperBoundTransformed());
        const double objectiveAtUpper = Execute();
        for (std::size_t entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            observationsAtUpper[entryObservation] = m_pObsGroup->GetObsPtr(static_cast<int>(entryObservation))->GetComputedVal(true, true);
        }

        // Lower bound: run the model and store the computed observations
        pParam->SetEstimatedValueTransformed(pParam->GetLowerBoundTransformed());
        const double objectiveAtLower = Execute();
        for (std::size_t entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            observationsAtLower[entryObservation] = m_pObsGroup->GetObsPtr(static_cast<int>(entryObservation))->GetComputedVal(true, true);
        }

        // Record the change in the objective, and add up the change in each observation
        objectiveChange[entryParameter] = std::fabs(objectiveAtUpper - objectiveAtLower);
        for (std::size_t entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            observationChange[entryObservation] += std::fabs(observationsAtUpper[entryObservation] - observationsAtLower[entryObservation]);
        }

        // Restore the initial parameter values before testing the next parameter
        m_pParamGroup->WriteParams(initialParameters.data());
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Exclude the parameters that do not change the objective
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    for (std::size_t entryParameter = 0; entryParameter < numberOfParameters; entryParameter++) {
        if (objectiveChange[entryParameter] <= NEARLY_ZERO) {
            // Warn, then hold the parameter at a constant value
            const std::string message = std::format("{} appears to be insensitive and has been set to a constant value", parameterNames[entryParameter]);
            LogError(ERR_INS_PARM, message.c_str());
            m_pParamGroup->ExcludeParam(parameterNames[entryParameter].c_str());
        }
    }

    /*----------------------------------------------------------------------------------------------------------------------------------------------------
    Exclude the observations that no parameter changes
    ----------------------------------------------------------------------------------------------------------------------------------------------------*/
    for (std::size_t entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
        if (observationChange[entryObservation] <= NEARLY_ZERO) {
            // Warn, then leave the observation out of the calibration
            const std::string message =
                std::format("{} appears to be insensitive and has been excluded from the calibration", observationNames[entryObservation]);
            LogError(ERR_INS_OBS, message.c_str());
            m_pObsGroup->ExcludeObs(observationNames[entryObservation].c_str());
        }
    }
}
