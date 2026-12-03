/**************************************************************************************************************************************************************
The algorithm class is the base class from which all other algorithms inheirit. It provides core functionality shared across all other algorithms.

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

// Whitespace as understood by the legacy input parsers
constexpr std::string_view kWhitespace = " \t\r\n";

/**************************************************************************************************************************************************************
IsWhitespace()

Returns true if the character is a space, tab, carriage return or line feed.
**************************************************************************************************************************************************************/
bool IsWhitespace(char c) {
    return kWhitespace.find(c) != std::string_view::npos;
}

/**************************************************************************************************************************************************************
Trimmed()

Returns a copy of the text without leading or trailing whitespace.
**************************************************************************************************************************************************************/
std::string Trimmed(std::string_view text) {
    // Locate the first and last non-whitespace characters
    const std::size_t first = text.find_first_not_of(kWhitespace);
    if (first == std::string_view::npos) {
        return {};
    }
    const std::size_t last = text.find_last_not_of(kWhitespace);

    // Copy the characters between them
    return std::string(text.substr(first, last - first + 1));
}

/**************************************************************************************************************************************************************
ToLower()

Returns a lower case copy of the text.
**************************************************************************************************************************************************************/
std::string ToLower(std::string text) {
    // Use the classic "C" locale so results do not depend on the user's locale settings
    const std::locale& classic = std::locale::classic();
    std::ranges::transform(text, text.begin(), [&classic](char c) { return std::tolower(c, classic); });
    return text;
}

/**************************************************************************************************************************************************************
Contains()

Returns true if the text contains the given part.
**************************************************************************************************************************************************************/
bool Contains(std::string_view text, std::string_view part) {
    return text.find(part) != std::string_view::npos;
}

/**************************************************************************************************************************************************************
Field()

Returns the whitespace-separated field at the given index (0 = first field), or an empty string if the line has fewer fields.
**************************************************************************************************************************************************************/
std::string Field(const std::string& line, int index) {
    // Stream the line one field at a time
    std::istringstream stream(line);
    std::string field;

    // Skip ahead to the requested field
    for (int entry = 0; entry <= index; entry++) {
        if (!(stream >> field)) {
            return {};
        }
    }
    return field;
}

/**************************************************************************************************************************************************************
NextFileName()

Reads a file name starting at 'pos'. File names can contain spaces and end at a tab, a ';', the end of the line, or a carriage return / line feed.
On return 'pos' is positioned after the name (and after the ';' separator, if present).
**************************************************************************************************************************************************************/
std::string NextFileName(std::string_view text, std::size_t& pos) {
    // Skip leading whitespace and separators
    while (pos < text.size() && (IsWhitespace(text[pos]) || text[pos] == ';')) {
        pos++;
    }

    // Read until a non-space whitespace character or a separator is reached
    const std::size_t start = pos;
    while (pos < text.size() && (text[pos] == ' ' || !IsWhitespace(text[pos])) && text[pos] != ';') {
        pos++;
    }
    std::string name(text.substr(start, pos - start));

    // Trim trailing spaces (required for Linux compatibility)
    name.erase(name.find_last_not_of(' ') + 1);

    // Skip past the separator to prevent future parse errors
    if (pos < text.size() && text[pos] == ';') {
        pos++;
    }
    return name;
}

/**************************************************************************************************************************************************************
SendString()

Sends a string, including its terminating null, to an MPI worker.
**************************************************************************************************************************************************************/
void SendString(std::string text, int workerRank, int tag) {
    MPI_Send(text.data(), static_cast<int>(text.size()) + 1, MPI_CHAR, workerRank, tag, MPI_COMM_WORLD);
}

/**************************************************************************************************************************************************************
class ConfigFile

Holds the lines of the Ostrich input file in memory and provides the token searches used by the constructor. Each search follows the rules of the
legacy FindToken(), CheckToken() and GetNxtDataLine() routines: lines starting with '#' are comments, and a token matches any line that contains it.
**************************************************************************************************************************************************************/
class ConfigFile {
public:
    // Read all lines of the file; exits the program if the file cannot be opened
    explicit ConfigFile(std::string fileName) : m_FileName(std::move(fileName)) {
        std::ifstream file(m_FileName);
        if (!file) {
            FileOpenFailure("Algorithm::CTOR", m_FileName.c_str());
        }

        // Store each line, without its line ending
        for (std::string line; std::getline(file, line);) {
            m_Lines.push_back(std::move(line));
        }
    }

    // Move back to the start of the file
    void Rewind() { m_Next = 0; }

    // Find the next line containing the token. On success the position moves past that line, otherwise the file is rewound.
    std::optional<std::string> Check(std::string_view token) {
        for (std::size_t entry = m_Next; entry < m_Lines.size(); entry++) {
            const std::string& line = m_Lines[entry];

            // Skip comments and lines without the token
            if (!line.starts_with('#') && Contains(line, token)) {
                m_Next = entry + 1;
                return line;
            }
        }

        // Token not found
        m_Next = 0;
        return std::nullopt;
    }

    // Find the next line containing the token; exits the program if the token is missing
    std::string Find(std::string_view token) {
        std::optional<std::string> line = Check(token);
        if (!line) {
            MissingTokenFailure(std::string(token).c_str(), m_FileName.c_str());
        }
        return line.value_or(std::string());
    }

    // Return the next trimmed line that is neither blank nor a comment; exits the program at the end of the file
    std::string Next() {
        while (m_Next < m_Lines.size()) {
            std::string line = Trimmed(m_Lines[m_Next++]);
            if (!line.empty() && !line.starts_with('#')) {
                return line;
            }
        }

        // Ran out of lines
        EndOfFileFailure("GetNxtDataLine", m_FileName.c_str());
        return {};
    }

private:
    std::string m_FileName;               // Name of the file, used in error messages
    std::vector<std::string> m_Lines;     // Lines of the file
    std::size_t m_Next = 0;               // Index of the next line to search
};

/**************************************************************************************************************************************************************
IsYes()

Returns true if the second field of the line starts with "yes" (any case).
**************************************************************************************************************************************************************/
bool IsYes(const std::string& line) {
    return ToLower(Field(line, 1)).starts_with("yes");
}

} // namespace


/**************************************************************************************************************************************************************
 default CTOR
**************************************************************************************************************************************************************/
Algorithm::Algorithm() {

    // Get the current directory and the input filename
    const std::string inFileName = GetInFileName();
    UnmoveableString exeDirName = GetExeDirName();

    // Read the input file into memory
    ConfigFile config(inFileName);

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Verify the structure of the input file
    --------------------------------------------------------------------------------------------------------------------------
    */
    // Check the input file for critical entries which have no reasonable defaults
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
    if (!subdirLine) {
        subdirLine = config.Check("ModelSubDir");
    }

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
        subdir = Trimmed(subdir);

        // Store into the shared executable directory buffer and the worker prefix
        const std::size_t count = subdir.copy(exeDirName, DEF_STR_SZ - 1);
        exeDirName[count] = '\0';
        m_DirPrefix = subdir;
    }


    /*
    --------------------------------------------------------------------------------------------------------------------------
    Setup the executable to be called during the OSTRICH run
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    const std::string execLine = config.Find("ModelExecutable");

    // The command follows the first space or tab after the token
    const std::size_t tokenStart = execLine.find_first_not_of(" \t");
    const std::size_t tokenEnd = execLine.find_first_of(kWhitespace, tokenStart);
    if (tokenEnd == std::string::npos || execLine[tokenEnd] == '\r' || execLine[tokenEnd] == '\n') {
        LogError(ERR_FILE_IO, "Model() : Unexpected end of input");
        ExitProgram(1);
    }

    // Read the (possibly space-containing) executable name
    std::size_t execPos = tokenEnd;
    m_ExecCmd = NextFileName(execLine, execPos);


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

        /*
        ----------------------------------------------------------------------------------------------------------------------
        Read in file pairs, taking care to preserve full path, even in the presence of long and space-separated filenames.
        ----------------------------------------------------------------------------------------------------------------------
        */
        // Template file, then model input file
        std::size_t pos = 0;
        std::string templateName = NextFileName(line, pos);
        std::string modelName = NextFileName(line, pos);

        // Push back into the vector of file pairs
        fileListPairs.push_back({ std::move(templateName), std::move(modelName) });
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in any extra model files, these will need to be copied to the model subdirectory.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (config.Check("BeginExtraFiles")) {
        //make sure end token exists
        config.Find("EndExtraFiles");
        config.Rewind();
        config.Find("BeginExtraFiles");

        for (std::string line = config.Next(); !Contains(line, "EndExtraFiles"); line = config.Next()) {
            // Extra file
            std::size_t pos = 0;
            AddToCleanupList(NextFileName(line, pos));
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in any extra model folders, these will need to be copied (along with their contects) to the model subdirectory.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (config.Check("BeginExtraDirs")) {
        //make sure end token exists
        config.Find("EndExtraDirs");
        config.Rewind();
        config.Find("BeginExtraDirs");

        for (std::string line = config.Next(); line != "EndExtraDirs"; line = config.Next()) {
            // Extra dir
            std::size_t pos = 0;
            const std::string extraDir = NextFileName(line, pos);

            // Copy the directory contents only when running in a model subdirectory
            if (exeDirName[0] != '.') {
                // Construct the path to the source directory
                const std::filesystem::path currentPath = std::filesystem::current_path();
                const std::filesystem::path sourcePath = currentPath / extraDir;

                // Add every file within the directory (relative to the current directory) to the cleanup list
                for (const auto& entry : std::filesystem::recursive_directory_iterator(sourcePath)) {
                    if (!entry.is_directory()) {
                        AddToCleanupList(entry.path().lexically_relative(currentPath).string());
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
    // todo: reenable this functionality
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("DisklessModel")) {
        if (IsYes(*line)) { m_bDiskless = true; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in solve on primary options
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SolveOnPrimary")) {
        if (IsYes(*line)) { m_bSolveOnPrimary = true; }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in the name of the batch file to run whenever a new 'best' solution is found.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("PreserveBestModel")) {
        //line format = 'PreserveBestModel   <var>'
        const std::string setting = ToLower(Field(*line, 1));

        if (setting == "yes") {
            m_bPreserveModelBest = true;
        }
        else if (setting == "no") {
            m_bPreserveModelBest = false;
        }
        else {
            // Convert the input command to a path
            std::filesystem::path preserveInput = setting;

            // Check that the script exists
            if (!std::filesystem::exists(preserveInput)) {
                const std::string message = "File for preserving model best output (|" + setting + "|) not found";
                std::cout << message << std::endl;
                LogError(ERR_FILE_IO, message.c_str());
                ExitProgram(1);
            }

            // Set the variables into the class fields
            m_bPreserveModelBest = true;
            m_PreserveBestCmd = preserveInput;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Check for alternate objective function (default is WSSE)
    --------------------------------------------------------------------------------------------------------------------------
    */
    // todo: reenable this functionality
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
    Read in flag to check sensitivities
    --------------------------------------------------------------------------------------------------------------------------
    */
    // todo: reenable this functionality
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("CheckSensitivities")) {
        if (IsYes(*line)) { m_bCheckGlobalSens = true; }
    }*/

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in flag to use surrogate models
    --------------------------------------------------------------------------------------------------------------------------
    */
    // todo: reenable this functionality
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("SurrogateApproach")) {
        if (IsYes(*line)) { m_bUseSurrogates = true; }
    }*/

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in flag to use SuperMUSE
    --------------------------------------------------------------------------------------------------------------------------
    */
    // todo: reenable this functionality (InitSuperMUSE() still reads the input file through a FILE*)
    /*bool bSMUSE = false;
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("SuperMUSE")) {
        if (IsYes(*line)) {
            EnableSuperMUSE();
            InitSuperMUSE(pInFile, (ModelABC*)this);
            bSMUSE = true;
        }
    }*/

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in flag to preserve model output files.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("PreserveModelOutput")) {
        const std::string setting = ToLower(Field(*line, 1));

        if (setting == "yes") {
            m_bPreserveModelOutput = true;

        } else if (setting == "no") {
            m_bPreserveModelOutput = false;

        } else {
            // Convert the input command to a path
            std::filesystem::path preserveInput = setting;

            // Check that the script exists
            if (!std::filesystem::exists(preserveInput)) {
                const std::string message = "File for preserving model output (|" + setting + "|) not found";
                std::cout << message << std::endl;
                LogError(ERR_FILE_IO, message.c_str());
                ExitProgram(1);
            }

            // Set the variables into the class fields
            m_bPreserveModelOutput = true;
            m_PreserveOutputCmd = preserveInput;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in warm start flag. This only applies if we want to restart Ostrich from a previously aborted or interrupted run in
    which the OstModel0.txt file has been preserved.
    --------------------------------------------------------------------------------------------------------------------------
    */
    // TODO: rework this process
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("WarmStart")) {
        if (IsYes(*line)) {
            std::cout << "Warm Start has been activated" << std::endl;
            std::cout << "Ostrich will resume a pervious search" << std::endl;

            m_bWarmStart = true;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in caching flag. This only applies if we want to search the history of model evaluations (stored in OstModel0.txt)
    prior to running the model. If the candidate solution has already been evaluated, it will be found in the cache and so we
    won't have to run the model.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("Caching")) {
        if (IsYes(*line)) {
            m_bCaching = true;
        }
    }

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in number of digits of precision in I/O.
    --------------------------------------------------------------------------------------------------------------------------
    */
    config.Rewind();
    if (const std::optional<std::string> line = config.Check("NumDigitsOfPrecision")) {
        // Parse the leading integer of the second field (an optional '+' sign is allowed)
        const std::string value = Field(*line, 1);
        const char* first = value.data();
        const char* last = value.data() + value.size();
        if (first != last && *first == '+') { first++; }

        // Keep the current setting if the value is not a number
        int precision = 0;
        if (std::from_chars(first, last, precision).ec == std::errc()) {
            m_Precision = precision;
        }

        // Check that the precision is in range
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
    // todo: reenable this functionality
    /*config.Rewind();
    if (const std::optional<std::string> line = config.Check("TelescopingStrategy")) {
        const std::string tscp = ToLower(Field(*line, 1));
        if (tscp == "convex-power") m_Telescope = TSCOPE_PVEX;
        if (tscp == "convex") m_Telescope = TSCOPE_CVEX;
        if (tscp == "linear") m_Telescope = TSCOPE_LINR;
        if (tscp == "concave") m_Telescope = TSCOPE_CAVE;
        if (tscp == "delayed-concave") m_Telescope = TSCOPE_DCVE;
    }*/

    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in BoxCox transformation, if any.
    --------------------------------------------------------------------------------------------------------------------------
    */
    // todo: reenable this functionality
    bool bBoxCox = false;
    double boxCoxValue = 1.00;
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



    /*
    --------------------------------------------------------------------------------------------------------------------------
    Read in the observation group information
    --------------------------------------------------------------------------------------------------------------------------
    */
    NEW_PRINT("ParameterGroup", 1);
    m_pParamGroup = new ParameterGroup(true);

    //check bounds on parameter group
    m_pParamGroup->CheckBounds();

    if ((m_ObjFuncId == OBJ_FUNC_WSSE) || (m_ObjFuncId == OBJ_FUNC_SAWE)) {
        NEW_PRINT("ObservationGroup", 1);
        m_pObsGroup = new ObservationGroup();
    }

    //setup the objective function
    if (m_ObjFuncId == OBJ_FUNC_WSSE) {
        NEW_PRINT("WSSE", 1);
        m_pObjFunc = new WSSE(m_pObsGroup, bBoxCox, boxCoxValue);
    }
    else if (m_ObjFuncId == OBJ_FUNC_SAWE) {
        NEW_PRINT("SAWE", 1);
        m_pObjFunc = new SAWE(m_pObsGroup);
    }
    else if (m_ObjFuncId == OBJ_FUNC_PATO) {
        NEW_PRINT("PATO", 1);
        m_pObjFunc = new PATO(m_pParamGroup);
    }
    else if (m_ObjFuncId == OBJ_FUNC_GCOP) {
        NEW_PRINT("GCOP", 1);
        m_pObjFunc = new GCOP(m_pParamGroup);
    }
    else {/* OBJ_FUNC_USER) */
        NEW_PRINT("USER", 1);
        m_pObjFunc = new UserObjFunc(GetOstExeOut());
    }

    if (m_pObjFunc->CalcMultiObjFunc(nullptr, -1) > 1) {
        m_bMultiObjProblem = true;
    }


    /*
    --------------------------------------------------------------------------------------------------------------------------
    Initialize surrogate models, if the surrogate-based approach is enabled.
    --------------------------------------------------------------------------------------------------------------------------
    */
    /*if (m_bUseSurrogates == true) {
        m_pDecision = new DecisionModule((ModelABC*)this);
    }

    CheckGlobalSensitivity();

    config.Rewind();
    if (config.Check("BeginParameterCorrection")) {
        m_pParameterCorrection = new ParameterCorrection(m_pParamGroup);
    }
    */

    IncCtorCount();

}

/***************************************************************************************************************************************************************
Free up memory.
**************************************************************************************************************************************************************/
void Algorithm::Destroy() {
    delete m_pObsGroup;
    delete m_pParamGroup;
    delete m_pParameterCorrection;
    delete m_pObjFunc;
    m_bPreserveModelBest = false;
    delete m_pDecision;

    // Free the list of extra files (todo: m_pFileCleanupList->Cleanup(GetExeDirName(), m_DirPrefix, 0) is disabled)
    delete m_pFileCleanupList;

    //cleanup diskless data if needed
    DisklessIsotherm(nullptr, nullptr);
    DisklessMcCammon(nullptr, nullptr);

    IncDtorCount();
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
PerformParameterCorrections()
**************************************************************************************************************************************************************/
void Algorithm::PerformParameterCorrections() {
    if (m_pParameterCorrection != nullptr) { m_pParameterCorrection->Execute(); }
}/* end PerformParameterCorrections() */


/**************************************************************************************************************************************************************
GetObjectiveFunctionString()

Returns the objective function string indicating its type
**************************************************************************************************************************************************************/
UnchangeableString Algorithm::GetObjectiveFunctionString() {
    return m_pObjFunc->GetObjFuncStr();
}

/**************************************************************************************************************************************************************
GetObjFuncPtr()

Returns a pointer to the objective function.
**************************************************************************************************************************************************************/
ObjectiveFunction* Algorithm::GetObjFuncPtr() {
    return m_pObjFunc;
}

/**************************************************************************************************************************************************************
GetObsGroupPtr()

Returns the observation group pointer
**************************************************************************************************************************************************************/
ObservationGroup* Algorithm::GetObsGroupPtr() {
    return m_pObsGroup;
}

/**************************************************************************************************************************************************************
GetParamGroupPtr()

Returns the parameter group pointer.
**************************************************************************************************************************************************************/
ParameterGroup* Algorithm::GetParamGroupPtr() {
    return m_pParamGroup;
}


/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerDirectory()

Sends the worker subdirectory stem from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerDirectory(int workerRank) {

    // Send the worker file stem to the secondary worker
    SendString(m_DirPrefix, workerRank, tag_directory);
}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerSolveCommand()

Sends the worker solve command from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerSolveCommand(int workerRank) {

    // Send the solve command to the secondary worker
    SendString(m_ExecCmd, workerRank, tag_solve);

}

/**************************************************************************************************************************************************************
MPI Communication - TerminateWorkers()

Sends the worker solve command from the primary to the secondary worker
**************************************************************************************************************************************************************/
void  Algorithm::TerminateWorkers() {
    // todo: build this function

    // Get the number of workers in the MPI space
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    for (int entryWorker = 1; entryWorker < numberOfMpiProcesses; entryWorker++) {
        SendWorkerContinue(entryWorker, false);
    }
}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerArchiveCommand()

Sends the worker archive command from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerArchiveCommand(int workerRank, bool bMPI) {

    // Define the variable that will be sent to the workers
    int sendValue;

    // Custom archive commands, if any
    const std::string outputCommand = m_PreserveOutputCmd.string();
    const std::string bestCommand = m_PreserveBestCmd.string();

    // Send information to preserve the individual model runs
    if (!m_bPreserveModelOutput) {
        // Model will not be preserved
        sendValue = 0;

        if (bMPI) {
            // Send configuration to MPI worker
            MPI_Send(&sendValue, 1, MPI_INT, workerRank, tag_archive, MPI_COMM_WORLD);

        } else {
            // Set configuration to the local primary worker
            m_primaryWorker.SetWorkerPreserveArchiveCommand(sendValue, outputCommand);
        }

    } else if (outputCommand.empty()) {
        // Model will be preserved with the the standard full archive method
        sendValue = 1;

        if (bMPI) {
            // Send configuration to MPI worker
            MPI_Send(&sendValue, 1, MPI_INT, workerRank, tag_archive, MPI_COMM_WORLD);

        } else {
            // Set configuration to the local primary worker
            m_primaryWorker.SetWorkerPreserveArchiveCommand(sendValue, outputCommand);
        }

    } else {
        // Model will be preserved with a custom archive command
        sendValue = 2;

        // Send the worker file stem to the secondary worker
        if (bMPI) {
            // Send configuration to MPI worker
            MPI_Send(&sendValue, 1, MPI_INT, workerRank, tag_archive, MPI_COMM_WORLD);
            SendString(outputCommand, workerRank, tag_archive);

        } else {
            // Set configuration to the local primary worker
            m_primaryWorker.SetWorkerPreserveArchiveCommand(sendValue, outputCommand);
        }
    }

    // Send information to preserve the best of the model run
    if (!m_bPreserveModelBest) {
        // Model will not be preserved
        sendValue = 0;

        if (bMPI) {
            // Send configuration to MPI worker
            MPI_Send(&sendValue, 1, MPI_INT, workerRank, tag_archive, MPI_COMM_WORLD);

        } else {
            // Set configuration to the local primary worker
            m_primaryWorker.SetWorkerPreserveBestCommand(sendValue, bestCommand);
        }

    } else if (bestCommand.empty()) {
        // Model will be preserved with the the standard full archive method
        sendValue = 1;

        if (bMPI) {
            // Send configuration to MPI worker
            MPI_Send(&sendValue, 1, MPI_INT, workerRank, tag_archive, MPI_COMM_WORLD);

        } else {
            // Set configuration to the local primary worker
            m_primaryWorker.SetWorkerPreserveBestCommand(sendValue, bestCommand);
        }

    } else {
        // Model will be preserved with a custom archive command
        sendValue = 2;

        if (bMPI) {
            // Send configuration to MPI worker
            MPI_Send(&sendValue, 1, MPI_INT, workerRank, tag_archive, MPI_COMM_WORLD);

            // Send the custom command to the secondary worker
            SendString(bestCommand, workerRank, tag_archive);

        } else {
            // Set configuration to the local primary worker
            m_primaryWorker.SetWorkerPreserveBestCommand(sendValue, bestCommand);
        }
    }
}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerExtraFiles()

Sends the extra filenames for the model from the primary to the secondary worker
**************************************************************************************************************************************************************/
void  Algorithm::ConfigureWorkerExtraFiles(int workerRank, bool bMPI) {

    // Collect the file names from the cleanup list
    std::vector<std::string> files;
    for (FileList* pCur = m_pFileCleanupList; pCur != nullptr; pCur = pCur->GetNext()) {
        files.emplace_back(pCur->GetName());
    }

    if (bMPI) {
        // Send the number of extra files to the worker
        int numberOfFiles = static_cast<int>(files.size());
        MPI_Send(&numberOfFiles, 1, MPI_INT, workerRank, tag_textLength, MPI_COMM_WORLD);

        // Send each file to the worker
        for (const std::string& fileName : files) {
            SendString(fileName, workerRank, tag_textFile);
        }

    } else {
        // Set into the primary worker
        m_primaryWorker.SetWorkerExtraFiles(files);
    }
}


/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerFilePairs()

Sends the file pairs from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerFilePairs(int workerRank, bool bMPI) {

    if (bMPI) {
        // Send the number of file pairs to the worker
        int numberOfFiles = static_cast<int>(fileListPairs.size());
        MPI_Send(&numberOfFiles, 1, MPI_INT, workerRank, tag_fileLength, MPI_COMM_WORLD);

        // Send each template and destination name to the worker
        for (const std::vector<std::string>& filePair : fileListPairs) {
            SendString(filePair[0], workerRank, tag_filePairs);
            SendString(filePair[1], workerRank, tag_filePairs);
        }

    } else {
        // Setup and set values in the local primary worker
        m_primaryWorker.SetWorkerFilePairs(fileListPairs);
    }
}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerObservations()

Sends the observations from from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerObservations(int workerRank, bool bMPI) {

    if (bMPI) {
        // Get the count variables
        int numberOfObservations = m_pObsGroup->GetNumObs();
        int numberOfGroups = m_pObsGroup->GetNumGroups();

        // Send the count variables
        MPI_Send(&numberOfObservations, 1, MPI_INT, workerRank, tag_obsLengthNum, MPI_COMM_WORLD);
        MPI_Send(&numberOfGroups, 1, MPI_INT, workerRank, tag_obsLengthGroup, MPI_COMM_WORLD);

        // Loop over the observations
        for (int entryObservation = 0; entryObservation < numberOfObservations; entryObservation++) {
            // Get the observations from the list
            Observation* obs = m_pObsGroup->GetObsPtr(entryObservation);

            // Get the numeric values from the observation
            double obsValue = obs->GetMeasuredValueUntransformed();
            double obsWeight = obs->GetWeightFactor();
            int obsLine = obs->GetLine();
            int obsColumn = obs->GetColumn();
            char obsToken = obs->GetToken();
            int obsAugValue = obs->IsAugmented() ? 1 : 0;

            // Send each observation component to the secondary worker
            SendString(obs->GetName(), workerRank, tag_obsName);
            MPI_Send(&obsValue, 1, MPI_DOUBLE, workerRank, tag_obsValue, MPI_COMM_WORLD);
            MPI_Send(&obsWeight, 1, MPI_DOUBLE, workerRank, tag_obsWeight, MPI_COMM_WORLD);
            SendString(obs->GetFileName(), workerRank, tag_obsFile);
            SendString(obs->GetKeyword(), workerRank, tag_obsKeyword);
            MPI_Send(&obsLine, 1, MPI_INT, workerRank, tag_obsLine, MPI_COMM_WORLD);
            MPI_Send(&obsColumn, 1, MPI_INT, workerRank, tag_obsColumn, MPI_COMM_WORLD);
            MPI_Send(&obsToken, 1, MPI_CHAR, workerRank, tag_obsToken, MPI_COMM_WORLD);
            MPI_Send(&obsAugValue, 1, MPI_INT, workerRank, tag_obsAugmented, MPI_COMM_WORLD);
            SendString(obs->GetGroup(), workerRank, tag_obsGroup);

        }

    } else {
        // Set the observation group into the workder
        m_primaryWorker.SetWorkerObservations(m_pObsGroup);
    }

}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkerParameterGroups()

Sends the parameters from from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkerParameterGroups(int workerRank, bool bMPI) {

    if (bMPI) {
        // Send the total number of parameters
        int numberOfTotalParameters = m_pParamGroup->GetNumParams() + m_pParamGroup->GetNumTiedParams();
        MPI_Send(&numberOfTotalParameters, 1, MPI_INT, workerRank, tag_paramTotalNum, MPI_COMM_WORLD);

        // Real parameters
        int numberOfRealParameters = m_pParamGroup->GetNumRealParams();
        MPI_Send(&numberOfRealParameters, 1, MPI_INT, workerRank, tag_paramTotalReal, MPI_COMM_WORLD);

        for (int entryParameter = 0; entryParameter < numberOfRealParameters; entryParameter++) {
            // Get the parameter from the group, casting to the correct type
            RealParam* param = static_cast<RealParam*>(m_pParamGroup->GetParamPtr(entryParameter));

            // Get the information from the parameter
            double sampleValue = param->ConvertOutVal(param->GetEstimatedValueTransformed());

            // Send the values to the worker
            SendString(param->GetName(), workerRank, tag_paramRealName);
            MPI_Send(&sampleValue, 1, MPI_DOUBLE, workerRank, tag_paramRealInit, MPI_COMM_WORLD);
            SendString(param->GetFixFmt(), workerRank, tag_paramRealFmt);
        }

        // Integer parameters
        // Value is offset by the number of real parameters to start indexing the pList correctly
        int numberOfIntegerParameters = m_pParamGroup->GetNumIntParams();
        MPI_Send(&numberOfIntegerParameters, 1, MPI_INT, workerRank, tag_paramTotalInt, MPI_COMM_WORLD);

        for (int entryParameter = numberOfRealParameters; entryParameter < numberOfRealParameters + numberOfIntegerParameters; entryParameter++) {
            // Get the parameter from the group, casting to the correct type
            IntParam* param = static_cast<IntParam*>(m_pParamGroup->GetParamPtr(entryParameter));

            // Get the information from the parameter
            int sampleValue = static_cast<int>(param->GetEstimatedValueTransformed());

            // Send the values to the worker
            SendString(param->GetName(), workerRank, tag_paramInitName);
            MPI_Send(&sampleValue, 1, MPI_INT, workerRank, tag_paramIntInit, MPI_COMM_WORLD);
        }

        // Tied parameters
        // These will appear as more real parameters on the secondary worker
        int numberOfTiedParameters = m_pParamGroup->GetNumTiedParams();
        MPI_Send(&numberOfTiedParameters, 1, MPI_INT, workerRank, tag_paramTotalReal, MPI_COMM_WORLD);

        for (int entryParameter = 0; entryParameter < numberOfTiedParameters; entryParameter++) {
            // Get the parameter from the group
            TiedParamABC* param = m_pParamGroup->GetTiedParamPtr(entryParameter);

            // Get the information from the parameter
            double sampleValue = param->GetEstimatedValueTransformed();

            // Send the values to the worker
            SendString(param->GetName(), workerRank, tag_paramRealName);
            MPI_Send(&sampleValue, 1, MPI_DOUBLE, workerRank, tag_paramRealInit, MPI_COMM_WORLD);
            SendString(param->GetFixFmt(), workerRank, tag_paramRealFmt);
        }

        // Geom parameters
        // These will appear as more real parameters on the secondary worker
        /*int numberOfGeomParameters = m_pParamGroup->m_NumGeom;
        MPI_Send(&numberOfGeomParameters, 1, MPI_INT, workerRank, tag_paramTotalReal, MPI_COMM_WORLD);

        for (int entryParameter = 0; entryParameter < numberOfGeomParameters; entryParameter++) {
            // Get the parameter from the group
            GeomParamABC* param = m_pParamGroup->GetGeomParamPtr(entryParameter);

            // Get the information from the parameter
            double sampleValue = param->GetEstimatedValueTransformed();

            // Send the values to the worker
            SendString(param->GetName(), workerRank, tag_paramRealName);
            MPI_Send(&sampleValue, 1, MPI_DOUBLE, workerRank, tag_paramRealInit, MPI_COMM_WORLD);
            SendString(param->GetFixFmt(), workerRank, tag_paramRealFmt);
        }*/
    } else {
        // Set values into the local primary worker
        m_primaryWorker.SetWorkerParameters(m_pParamGroup);
    }

}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureSolveCounts()

Sends the number of previous solves from from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureSolveCounts(int workerRank, bool bMPI, int solves) {

    if (bMPI) {
        // Send the number of previous solves
        MPI_Send(&solves, 1, MPI_INT, workerRank, tag_counts, MPI_COMM_WORLD);

    } else {
        // Set values into the local primary worker
        m_primaryWorker.SetSolveCounter(solves);
    }

}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureObjectiveType()

Sends the objective type (single or multi) and the number of objectives from the primary to the secondary worker
**************************************************************************************************************************************************************/
void Algorithm::ConfigureObjectiveType(int workerRank, bool bMPI) {

    if (bMPI) {
        MPI_Send(&m_ObjectiveType, 1, MPI_INT, workerRank, tag_objective, MPI_COMM_WORLD);
        MPI_Send(&m_NumObjectives, 1, MPI_INT, workerRank, tag_objective, MPI_COMM_WORLD);

    } else {
        m_primaryWorker.SetObjectiveType(m_ObjectiveType, m_NumObjectives);
    }
}

/**************************************************************************************************************************************************************
SetMultiObjective()

Configures a multi-objective solution, in which each solve returns one objective per observation group (WSSE). This must be called before ConfigureWorkers().
Preserving the best model is not available for multi-objective solutions and is disabled.
**************************************************************************************************************************************************************/
void Algorithm::SetMultiObjective(int numberOfObjectives) {

    m_ObjectiveType = multi;
    m_NumObjectives = (std::max)(numberOfObjectives, 1);   // parentheses guard against the Windows max() macro

    if (m_bPreserveModelBest) {
        m_bPreserveModelBest = false;
        LogError(ERR_FILE_IO, "PreserveBestModel is not available for multi-objective algorithms and has been disabled.");
        std::cout << "PreserveBestModel is not available for multi-objective algorithms and has been disabled." << std::endl;
    }
}

/**************************************************************************************************************************************************************
MPI Communication - ConfigureWorkers()

Sends all necessary information from the primary to the secondary workers
**************************************************************************************************************************************************************/
void Algorithm::ConfigureWorkers(const std::vector<int>& solveCounts) {

    // Get the number of workers in the MPI space
    int numberOfMpiProcesses;
    MPI_Comm_size(MPI_COMM_WORLD, &numberOfMpiProcesses);

    // Loop on the workers and send the information
    for (int entryWorker = 1; entryWorker < numberOfMpiProcesses; entryWorker++) {

        // Configure the worker directory
        ConfigureWorkerDirectory(entryWorker);

        // Configure the worker solve command
        ConfigureWorkerSolveCommand(entryWorker);

        // Configure the worker archive command
        ConfigureWorkerArchiveCommand(entryWorker, true);

        // Get the extra files from the directory
        ConfigureWorkerExtraFiles(entryWorker, true);

        // Get the file pairs for the templates and working files
        ConfigureWorkerFilePairs(entryWorker, true);

        // Get the observations for comparison
        ConfigureWorkerObservations(entryWorker, true);

        // Get the parameters for the analysis
        ConfigureWorkerParameterGroups(entryWorker, true);

        // Configure solve counts
        ConfigureSolveCounts(entryWorker, true, solveCounts[entryWorker]);

        // Configure the objective type
        ConfigureObjectiveType(entryWorker, true);

    }

    // Setup the primary worker if using
    if (m_bSolveOnPrimary) {
        // Construct a local model worker
        m_primaryWorker = ModelWorker(false);

        // Configure the worker directory
        m_primaryWorker.SetWorkerDirectory(m_DirPrefix);

        // Configure the worker solve command
        m_primaryWorker.SetWorkerSolveCommand(m_ExecCmd);

        // Configure the worker archive command
        ConfigureWorkerArchiveCommand(0, false);

        // Get the extra files from the directory
        ConfigureWorkerExtraFiles(0, false);

        // Get the file pairs for the templates and working files
        ConfigureWorkerFilePairs(0, false);

        // Get the observations for comparison
        ConfigureWorkerObservations(0, false);

        // Get the parameters for the analysis
        ConfigureWorkerParameterGroups(0, false);

        // Configure solve counts
        ConfigureSolveCounts(0, false, solveCounts[0]);

        // Configure the objective type
        ConfigureObjectiveType(0, false);

        // Configure the worker directory
        m_primaryWorker.SetupWorker();
    }

}

/**************************************************************************************************************************************************************
MPI Communication - SendWorkerParameters()

Sends parameters from the primary to the secondary workers
**************************************************************************************************************************************************************/
void Algorithm::SendWorkerParameters(int workerRank, int alternativeIndex, const std::vector<double>& parametersRegular) {

    // Create a vector to hold the parameters, with the index as the first entry
    std::vector<double> parametersTemp;
    parametersTemp.push_back(static_cast<double>(alternativeIndex));

    // Convert the parameters from transformation to normal space
    for (int entryParameter = 0; entryParameter < m_pParamGroup->m_NumParams; entryParameter++) {
        // Extract the pointer
        ParameterABC *param = m_pParamGroup->GetParamPtr(entryParameter);

        // Update the parameter with the converted value
        param->SetEstimatedValueTransformed(parametersRegular[entryParameter]);

        // Get the converted value
        if (entryParameter < m_pParamGroup->m_NumRealParams) {
            // Real value. Transformation is permitted.
            parametersTemp.push_back(param->ConvertOutVal(parametersRegular[entryParameter]));
        } else {
            // Integer value. Send the rounded, clamped value stored by the parameter group
            parametersTemp.push_back(param->GetEstimatedValueTransformed());
        }
    }

    // Update the tied parameters
    for (int entryParameter = 0; entryParameter < m_pParamGroup->m_NumTied; entryParameter++) {
        // Extract the pointer
        TiedParamABC* param = m_pParamGroup->GetTiedParamPtr(entryParameter);

        // Get the updated value
        parametersTemp.push_back(param->GetEstimatedValueTransformed());
    }

    // Send the index and parameters to the secondary worker
    MPI_Ssend(parametersTemp.data(), static_cast<int>(parametersTemp.size()), MPI_DOUBLE, workerRank, tag_data, MPI_COMM_WORLD);

}

/**************************************************************************************************************************************************************
MPI Communication - SendWorkerContinue()

Sends parameters from the primary to the secondary workers
**************************************************************************************************************************************************************/
void Algorithm::SendWorkerContinue(int workerRank, bool workerContinue) {

    int transferValue = workerContinue ? 1 : 0;
    MPI_Ssend(&transferValue, 1, MPI_INT, workerRank, tag_continue, MPI_COMM_WORLD);

}

/**************************************************************************************************************************************************************
MPI Communication - SendWorkerPreservebest()

Sends parameters from the primary to the secondary workers
**************************************************************************************************************************************************************/
void Algorithm::SendWorkerPreserveBest(int workerRank, bool preserveModel) {

    int transferValue = preserveModel ? 1 : 0;
    MPI_Ssend(&transferValue, 1, MPI_INT, workerRank, tag_preserveBest, MPI_COMM_WORLD);
}


/**************************************************************************************************************************************************************
MPI Communication - ReceiveWorkerPreserveBest()

Sends from worker that the model preserve is complete
**************************************************************************************************************************************************************/
void Algorithm::ReceiveWorkerPreserveBest() {

    int transferValue;
    MPI_Recv(&transferValue, 1, MPI_INT, MPI_ANY_SOURCE, tag_preserveBest, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
}


/**************************************************************************************************************************************************************
MPI Communication - ManagePreserveBest()

Manages the process for preserving the best model
**************************************************************************************************************************************************************/
void Algorithm::ManagePreserveBest(double &solutionObjective, double alternativeObjective, MPI_Status mpiStatus) {


    if (m_bPreserveModelBest) {
        // Determine if the worker should archive the model
        if (alternativeObjective < solutionObjective) {
            // Solution value is better the previous best solution.
            // Replace the objective value
            solutionObjective = alternativeObjective;

            // Tell the worker to preserve the model
            SendWorkerPreserveBest(mpiStatus.MPI_SOURCE, true);

            // Wait for confirmation
            ReceiveWorkerPreserveBest();

        }
        else {
            // Tell the worker not to preserve the output
            SendWorkerPreserveBest(mpiStatus.MPI_SOURCE, false);
        }
    }
}


/**************************************************************************************************************************************************************
MPI Communication - ManageSingleObjectiveIterations()

Manages the solution of a set of parameter alternatives when using a single objective function
**************************************************************************************************************************************************************/
void Algorithm::ManageSingleObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex, [[maybe_unused]] int numberOfParameters,
                                                std::vector<double>& returnArray) {

    // Create a copy of the current best objective function
    double bestObjectiveIteration = m_BestObjective;

    // If caching is enabled, check the solutions against the list of values to be created
    std::vector<int> indicesToSolve;
    for (int entryAlternative = startingIndex; entryAlternative < std::ssize(parameters); entryAlternative++) {

        if (parameters[entryAlternative].empty()) {
            // The parameter set has been flagged as invalid for this analysis and shouldn't be computed. This is typically done for vector alignment purposes
            // Set the resulting objective to infinity
            returnArray[entryAlternative] = kInfinity;

        } else if (m_bCaching) {
            // Caching is enabled. Check that the member is not in the cache
            const auto itr = std::ranges::find(m_CacheMembers, parameters[entryAlternative]);

            if (itr == m_CacheMembers.end()) {
                // Alternative is not present in the cache. Add it to be solved.
                indicesToSolve.push_back(entryAlternative);

            } else {
                // Log the cache hit
                m_NumCacheHits++;

                // Add the objective to the result vector
                returnArray[entryAlternative] = m_CacheObjectives[std::distance(m_CacheMembers.begin(), itr)];
            }

        } else {
            // Caching is not enabled. Add it to the solve list
            indicesToSolve.push_back(entryAlternative);
        }
    }

    // Setup the request space
    MPI_Message mpiMessage;
    MPI_Status mpiStatus;

    int requestFlag = 1;
    int sendFlag = 1;

    // Set the counter variables
    int sendCounter = 0;
    int receiveCounter = 0;

    // Loop and send work to the secondary workers as they become available
    while (sendCounter < std::ssize(indicesToSolve)){
        // Get the rank number of a secondary worker waiting for work
        int workerRank, workerValue;

        // Receive until no more receives are available
        while (requestFlag) {
            // Attempt to receive from the workers
            MPI_Improbe(MPI_ANY_SOURCE, tag_data, MPI_COMM_WORLD, &requestFlag, &mpiMessage, &mpiStatus);

            // Handle any available receives
            if (requestFlag) {
                try {
                    // Get the alternative index and objective function from the secondary worker
                    std::array<double, 2> data;
                    MPI_Mrecv(data.data(), static_cast<int>(data.size()), MPI_DOUBLE, &mpiMessage, &mpiStatus);
                    const int alternativeIndex = static_cast<int>(data[0]);

                    // Set the objective value into the objective array
                    returnArray[alternativeIndex] = data[1];

                    // Store the alternative into the cache, if enabled
                    if (m_bCaching) {
                        m_CacheMembers.push_back(parameters[alternativeIndex]);
                        m_CacheObjectives.push_back(data[1]);
                    }

                    // Check if the alternative should be preserved
                    ManagePreserveBest(bestObjectiveIteration, data[1], mpiStatus);

                } catch (...) {
                    // Read from the secondary worker failed. Fail by keeping the infinite value in the array
                }

                // Increment the receive counter
                receiveCounter++;

                // Increment the solve counter
                m_NumSolves++;
            }
        }

        // Send until no more workers are available
        while (sendFlag) {
            // Attempt to send to the workers
            MPI_Improbe(MPI_ANY_SOURCE, tag_continue, MPI_COMM_WORLD, &sendFlag, &mpiMessage, &mpiStatus);

            // Handle any available sends
            if (sendFlag) {
                // Worker is available to accept work. Go through the steps to send work to it.
                // Receive the continue flag from the worker
                MPI_Mrecv(&workerValue, 1, MPI_INT, &mpiMessage, &mpiStatus);

                // Extract the worker rank from the status request
                workerRank = mpiStatus.MPI_SOURCE;

                // Transmit a continue flag to the idle secondary worker
                SendWorkerContinue(workerRank, true);

                // Include the tied parameters
                std::vector<double> parametersWithTied = AddTiedParametersToAlternative(parameters[indicesToSolve[sendCounter]]);

                // Transmit the parameteres to the worker to solve
                SendWorkerParameters(workerRank, indicesToSolve[sendCounter], parametersWithTied);

                // Increment the send counter
                sendCounter++;

                // Stop sending if all values have been completed
                if (sendCounter == std::ssize(indicesToSolve)) {
                    break;
                }
            }
        }

        // Solve on the primary worker if enabled
        if (m_bSolveOnPrimary && sendCounter < std::ssize(indicesToSolve)) {
            // Include the tied parameters
            std::vector<double> parametersWithTied = AddTiedParametersToAlternative(parameters[indicesToSolve[sendCounter]]);

            // Set the parameters on the primary worker
            m_primaryWorker.SetStandardParameters(parametersWithTied);

            // Attempt to solve the model
            try {
                // Solve the model
                double objective =  m_primaryWorker.StdExecute(0);
                returnArray[indicesToSolve[sendCounter]] = objective;

                // Store the alternative into the cache, if enabled
                if (m_bCaching) {
                    m_CacheMembers.push_back(parameters[indicesToSolve[sendCounter]]);
                    m_CacheObjectives.push_back(objective);
                }

                // Check if the alternative should be preserved
                if (m_bPreserveModelBest && objective < bestObjectiveIteration) {
                    // Objective has improved. Swap with the current value
                    bestObjectiveIteration = objective;

                    // Preserve the best model
                    m_primaryWorker.PreserveBestModel(true);
                }

                if (m_bPreserveModelOutput){
                    // Preserve the model
                    m_primaryWorker.PreserveArchiveModel();
                }

            }
            catch (...){
                // Solution failed. Fail by keeping the infinite value in the array
            }

            // Increment all the counters
            sendCounter++;
            receiveCounter++;
            m_NumSolves++;

        }

        // Reset the flags for the next loop
        requestFlag = 1;
        sendFlag = 1;

    }

    // All alternatives have been sent. Receive all of the solutions
    while (receiveCounter < std::ssize(indicesToSolve)) {
        // Determine if we can receive any values
        MPI_Improbe(MPI_ANY_SOURCE, tag_data, MPI_COMM_WORLD, &requestFlag, &mpiMessage, &mpiStatus);
        if (requestFlag) {
            // Get the alternative index and objective function from the secondary worker
            std::array<double, 2> data;
            MPI_Mrecv(data.data(), static_cast<int>(data.size()), MPI_DOUBLE, &mpiMessage, &mpiStatus);
            const int alternativeIndex = static_cast<int>(data[0]);

            // Set the objective value into the objective array
            returnArray[alternativeIndex] = data[1];

            // Store the alternative into the cache, if enabled
            if (m_bCaching) {
                m_CacheMembers.push_back(parameters[alternativeIndex]);
                m_CacheObjectives.push_back(data[1]);
            }

            // Check if the alternative should be preserved
            ManagePreserveBest(bestObjectiveIteration, data[1], mpiStatus);

            // Increment the receive counter
            receiveCounter++;

            // Increment the solve counter
            m_NumSolves++;
        }
    }
}

/**************************************************************************************************************************************************************
StoreMultiObjectiveResult()

Stores the objectives of a solved alternative and adds the alternative to the cache, if enabled
**************************************************************************************************************************************************************/
void Algorithm::StoreMultiObjectiveResult(const std::vector<std::vector<double>>& parameters, std::vector<std::vector<double>>& objectives,
                                          int alternativeIndex, std::vector<double> result) {

    // Keep a copy for the cache before moving the result into place
    if (m_bCaching) {
        m_CacheMembers.push_back(parameters[alternativeIndex]);
        m_CacheMultiObjectives.push_back(result);
    }

    objectives[alternativeIndex] = std::move(result);
}

/**************************************************************************************************************************************************************
MPI Communication - ManageMultiObjectiveIterations()

Manages the solution of a set of parameter alternatives when using multiple objective functions. Each entry of the objectives vector receives the vector
of objectives (one per observation group) of the corresponding alternative. SetMultiObjective() must be called before the workers are configured.
**************************************************************************************************************************************************************/
void Algorithm::ManageMultiObjectiveIterations(const std::vector<std::vector<double>>& parameters, int startingIndex,
                                               std::vector<std::vector<double>>& objectives) {

    // Size of the message returned by a worker: the alternative index followed by the objectives
    int messageSize = m_NumObjectives + 1;
    const std::vector<double> failed(m_NumObjectives, kInfinity);

    // Make sure the result vector is large enough
    if (objectives.size() < parameters.size()) {
        objectives.resize(parameters.size(), failed);
    }

    // If caching is enabled, check the solutions against the list of values to be created
    std::vector<int> indicesToSolve;
    for (int entryAlternative = startingIndex; entryAlternative < std::ssize(parameters); entryAlternative++) {

        if (parameters[entryAlternative].empty()) {
            // The parameter set has been flagged as invalid for this analysis and shouldn't be computed
            objectives[entryAlternative] = failed;

        } else if (m_bCaching) {
            // Caching is enabled. Check that the member is not in the cache
            const auto itr = std::ranges::find(m_CacheMembers, parameters[entryAlternative]);

            if (itr == m_CacheMembers.end()) {
                indicesToSolve.push_back(entryAlternative);
            } else {
                m_NumCacheHits++;
                objectives[entryAlternative] = m_CacheMultiObjectives[std::distance(m_CacheMembers.begin(), itr)];
            }

        } else {
            indicesToSolve.push_back(entryAlternative);
        }
    }

    // Setup the request space
    MPI_Message mpiMessage;
    MPI_Status mpiStatus;

    int requestFlag = 1;
    int sendFlag = 1;

    // Set the counter variables
    int sendCounter = 0;
    int receiveCounter = 0;
    std::vector<double> data(messageSize);

    // Loop and send work to the secondary workers as they become available
    while (sendCounter < std::ssize(indicesToSolve)) {
        int workerRank, workerValue;

        // Receive until no more receives are available
        while (requestFlag) {
            MPI_Improbe(MPI_ANY_SOURCE, tag_data, MPI_COMM_WORLD, &requestFlag, &mpiMessage, &mpiStatus);

            if (requestFlag) {
                try {
                    // Get the alternative index and objectives from the secondary worker
                    MPI_Mrecv(data.data(), messageSize, MPI_DOUBLE, &mpiMessage, &mpiStatus);
                    StoreMultiObjectiveResult(parameters, objectives, static_cast<int>(data[0]), std::vector<double>(data.begin() + 1, data.end()));

                } catch (...) {
                    // Read from the secondary worker failed. Fail by keeping the infinite values in the array
                }

                receiveCounter++;
                m_NumSolves++;
            }
        }

        // Send until no more workers are available
        while (sendFlag) {
            MPI_Improbe(MPI_ANY_SOURCE, tag_continue, MPI_COMM_WORLD, &sendFlag, &mpiMessage, &mpiStatus);

            if (sendFlag) {
                // Worker is available to accept work. Receive the continue flag from the worker.
                MPI_Mrecv(&workerValue, 1, MPI_INT, &mpiMessage, &mpiStatus);
                workerRank = mpiStatus.MPI_SOURCE;

                // Transmit a continue flag and the parameters to the idle secondary worker
                SendWorkerContinue(workerRank, true);
                std::vector<double> parametersWithTied = AddTiedParametersToAlternative(parameters[indicesToSolve[sendCounter]]);
                SendWorkerParameters(workerRank, indicesToSolve[sendCounter], parametersWithTied);

                sendCounter++;
                if (sendCounter == std::ssize(indicesToSolve)) {
                    break;
                }
            }
        }

        // Solve on the primary worker if enabled
        if (m_bSolveOnPrimary && sendCounter < std::ssize(indicesToSolve)) {
            std::vector<double> parametersWithTied = AddTiedParametersToAlternative(parameters[indicesToSolve[sendCounter]]);
            m_primaryWorker.SetStandardParameters(parametersWithTied);

            try {
                StoreMultiObjectiveResult(parameters, objectives, indicesToSolve[sendCounter], m_primaryWorker.ExecuteMulti());

                if (m_bPreserveModelOutput) {
                    m_primaryWorker.PreserveArchiveModel();
                }
            }
            catch (...) {
                // Solution failed. Fail by keeping the infinite values in the array
            }

            sendCounter++;
            receiveCounter++;
            m_NumSolves++;
        }

        // Reset the flags for the next loop
        requestFlag = 1;
        sendFlag = 1;
    }

    // All alternatives have been sent. Receive all of the solutions
    while (receiveCounter < std::ssize(indicesToSolve)) {
        MPI_Improbe(MPI_ANY_SOURCE, tag_data, MPI_COMM_WORLD, &requestFlag, &mpiMessage, &mpiStatus);
        if (requestFlag) {
            MPI_Mrecv(data.data(), messageSize, MPI_DOUBLE, &mpiMessage, &mpiStatus);
            StoreMultiObjectiveResult(parameters, objectives, static_cast<int>(data[0]), std::vector<double>(data.begin() + 1, data.end()));

            receiveCounter++;
            m_NumSolves++;
        }
    }
}

/**************************************************************************************************************************************************************
AddTiedParametersToAlternative()

Sets the alternative into the parameter group and returns it with the resulting tied parameter values appended.
**************************************************************************************************************************************************************/
std::vector<double> Algorithm::AddTiedParametersToAlternative(const std::vector<double>& parameters) {

    // Copy the alternative so integer parameters can be replaced with their rounded values
    std::vector<double> parametersWithTied = parameters;

    // Need to introduce tied parameters here
    // Set the alternative values into the parameter object
    for (int entryParameter = 0; entryParameter < m_pParamGroup->GetNumParams(); entryParameter++) {
        // Get the parameter
        ParameterABC* temp = m_pParamGroup->GetParamPtr(entryParameter);

        // Set the value into the parameter
        temp->SetEstimatedValueTransformed(parameters[entryParameter]);

        // Integer value. Use the rounded, clamped value stored by the parameter
        // so the model receives exactly what OSTRICH records
        if (entryParameter >= m_pParamGroup->GetNumRealParams()) {
            parametersWithTied[entryParameter] = temp->GetEstimatedValueTransformed();
        }
    }

    // Append the tied parameter values
    for (int entryParameterTied = 0; entryParameterTied < m_pParamGroup->GetNumTiedParams(); entryParameterTied++) {
        parametersWithTied.push_back(m_pParamGroup->GetTiedParamPtr(entryParameterTied)->GetEstimatedValueTransformed());
    }

    // Return the updated parameters
    return parametersWithTied;
}



/**************************************************************************************************************************************************************
GetBestSingleObjective()

Retrieves the chromosome value and index that has the best fitness value.
**************************************************************************************************************************************************************/
void Algorithm::GetBestSingleObjective(const std::vector<double>& objectives, double& bestObjective, int& bestIndex) {

    // The first entry with the lowest objective is the best
    const auto best = std::ranges::min_element(objectives);
    bestIndex = static_cast<int>(std::distance(objectives.begin(), best));
    bestObjective = *best;

}


/**************************************************************************************************************************************************************
FindPreviousBest()

Sets the best objective and alternative from the solves of a previous run. Each solve holds the solve number, the objective and then the parameters.
**************************************************************************************************************************************************************/
void Algorithm::FindPreviousBest(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Define placeholders for evaluation
    double bestObjectiveRestart = kInfinity;
    std::vector<double> bestParametersRestart;

    // Search every solve of every worker
    for (const auto& workerSolves : previousSolves) {
        for (const std::vector<double>& solve : workerSolves) {
            if (solve[1] < bestObjectiveRestart) {
                // Update the objective and parameters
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
        solveCounter += static_cast<int>(workerSolves.size());
    }

    // Set into the parent algorith class
    m_NumSolves = solveCounter;
}

/**************************************************************************************************************************************************************
AdjustSecondaryCounts()

Returns the number of previous solves for each worker rank.
**************************************************************************************************************************************************************/
std::vector<int> Algorithm::AdjustSecondaryCounts(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Define the solve counter
    std::vector<int> solveCounter;

    // Handle solve on primary
    int startingIndex = 0;

    if (!m_bSolveOnPrimary) {
        solveCounter.push_back(0);
        startingIndex++;
    }

    // Loop and count the nubmer of solves
    for (int entryWorker = startingIndex; entryWorker < std::ssize(previousSolves); entryWorker++) {
        solveCounter.push_back(static_cast<int>(previousSolves[entryWorker].size()));
    }

    // Return to the calling function
    return solveCounter;

}

/**************************************************************************************************************************************************************
UpdateCache()

Fills the solve cache with the solves of a previous run.
**************************************************************************************************************************************************************/
void Algorithm::UpdateCache(const std::vector<std::vector<std::vector<double>>>& previousSolves) {

    // Define the data holders
    std::vector<double> objectivesRestart;
    std::vector<std::vector<double>> parametersRestart;

    // Each solve holds the solve number, the objective and then the parameters
    for (const auto& workerSolves : previousSolves) {
        for (const std::vector<double>& solve : workerSolves) {
            objectivesRestart.push_back(solve[1]);
            parametersRestart.emplace_back(solve.begin() + 2, solve.end());
        }
    }

    // Set values into the cache data
    m_CacheObjectives = std::move(objectivesRestart);
    m_CacheMembers = std::move(parametersRestart);

}


/**************************************************************************************************************************************************************
CalculateConvergence()

Compares the population to the current best value in a standard manner across all algorithm implementations. 
**************************************************************************************************************************************************************/
double Algorithm::CalculateConvergence(double median) {
    // Define an initial placeholder value for the convergence
    double convergence = INFINITY;

    // Handle the convergence calculation based on the magnitude of the median
    if (median != 0) {
        // The median is nonzero, which means the normal process should be followed
        convergence = fabs((median - m_BestObjective) / median);
    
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
CheckGlobalSensitivity()

Checks that each observation is sensitive to at least one parameter over the range of possible parameter values. If an observation is not sensitive to any
parameters, a warning will be reported and the observation will be ignored in the calibration.

Also checks the sensitivity of each parameter. If a given parameter does not affect the objective function over the entire parameter range, a warning will
be reported and the parameter will be ignored in the calibration.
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
} /* end CheckGlobalSensitivity() */

