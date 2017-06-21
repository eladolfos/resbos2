#include "Process.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Settings.hh"
#include "ThreadPool.hh"
#include "ProcessFactory.hh"
#include "Enums.hh"
#include "Convolution.hh"
#include "Resummation.hh"
#include "Asymptotic.hh"
#include "DeltaSigma.hh"

std::mutex pdfThreadMutex;
ThreadPool *pool;
std::thread::id mainThread;

int main() {
    // Testing Convolutions
    // Default config file to be used
    std::string processFile = "resbos.config";
    std::string modelFile = "standard.dat";
    std::string cutFile = "cuts.dat";
    std::vector<std::string> cfgFiles = {processFile, cutFile, modelFile};
    IO::Settings *settings = new IO::Settings(cfgFiles);

    // PDF Initialization
    Utility::PDF* pdf = new Utility::PDF(settings);
    std::map<std::thread::id,Utility::PDF*> pdfs;
    int nThreads = 4;
    pool = new ThreadPool(nThreads);
    pool -> GetIDs();
    std::vector<std::thread::id> ids(nThreads);
    for(int i = 0; i < nThreads; i++) {
        pdfs[pool->GetID(i)] = new Utility::PDF(settings);
    }
    pdfs[std::this_thread::get_id()] = pdf;
    mainThread = std::this_thread::get_id();
    Utility::Hoppet* hoppet = new Utility::Hoppet(pdf -> GetPDF(), settings -> GetSetting<double>("mc"), settings -> GetSetting<double>("mb"), settings -> GetSetting<double>("mt"), 36);

    // Setup the process class
    Process::Process *process = Process::ProcessFactory::Get() -> CreateProcess(settings -> GetSetting<std::string>("Process"));
    if(process == NULL) throw std::runtime_error("Process: Invalid Process type");
    process -> pdf = pdf;
    process -> Initialize(settings);

    // Calculate the needed convolution grids if needed
    Calc::Convolution *convolution = new Calc::Convolution(91.18,91.18,settings->GetSetting<int>("COrder"),Scheme::CSS,process, settings);
    //Check for each grid before generating it. If it exists load it instead
    std::vector<Conv> convs = {Conv::C1,Conv::C1P1,Conv::C1P1P1,Conv::C1P2,Conv::C2,Conv::C2P1};
    for(auto conv : convs) {
        if(Calc::CheckGrid(settings,conv)) convolution->LoadGrid(settings,conv);
        else {
            convolution->GenerateGrid(pdfs,hoppet,conv);
            convolution->SaveGrid(settings,conv);
        }
    }
    convolution->GenerateGrid(pdfs,hoppet,Conv::C);
    delete pool;

    // Store the grids into the process class for later use
    process ->  SetConvolutions(convolution);

    // Setup asymptotic class and test it
    Calc::Asymptotic asym(process,settings);
    asym.Test();
    std::vector<double> resultAsym = asym.GetAsymptotic(91.18,3,0);
    std::cout << resultAsym[0] << std::endl;

    // Setup DeltaSigma class and test it
    Calc::DeltaSigma delSig(process,settings);
    delSig.Test();
    std::vector<double> resultDelSig = delSig.GetDeltaSigma(91.18,3,0);
    std::cout << resultDelSig[0] << std::endl;

    // Setup resummation class and test it
    Calc::Resummation resum(process,settings);
    std::vector<double> result = resum.GetResummation(91.18,3,0);
    std::cout << result[0] << std::endl;

    std::cout << process->pdf->Apdf(2,1.13975E-2,91.18)+convolution->GetConv(2,1.13975E-2,91.18,Conv::C1)*process->pdf->Alpi(91.18)+convolution->GetConv(2,1.13975E-2,91.18,Conv::C2)*pow(process->pdf->Alpi(91.18),2) << std::endl;
    std::cout << convolution->GetConv(2,1.13975E-2,91.18,Conv::C) << std::endl;
    return 0;
}
