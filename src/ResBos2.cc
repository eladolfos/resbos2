#include "Process.hh"
#include "Pdf.hh"
#include "HoppetInterface.hh"
#include "Settings.hh"
#include "ThreadPool.hh"
#include "ProcessFactory.hh"
#include "Enums.hh"
#include "Convolution.hh"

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

    // Calculate the needed convolution grids if needed
    Calc::Convolution convolution(91.18,91.18,2,Scheme::CSS,process);
    //Check for each grid before generating it. If it exists load it instead
    if(Calc::CheckGrid(settings,Conv::C1)) convolution.LoadGrid(settings,Conv::C1);
    else {
        convolution.GenerateGrid(pdfs,hoppet,Conv::C1);
        convolution.SaveGrid(settings,Conv::C1);
    }
    //if(Calc::CheckGrid(settings,Conv::C1P1)) convolution.LoadGrid(settings,Conv::C1P1);
    //else {
    //    convolution.GenerateGrid(pdfs,hoppet,Conv::C1P1);
    //    convolution.SaveGrid(settings,Conv::C1P1);
    //}
    //if(Calc::CheckGrid(settings,Conv::C1P1P1)) convolution.LoadGrid(settings,Conv::C1P1P1);
    //else {
    //    convolution.GenerateGrid(pdfs,hoppet,Conv::C1P1P1);
    //    convolution.SaveGrid(settings,Conv::C1P1P1);
    //}
    //if(Calc::CheckGrid(settings,Conv::C1P2)) convolution.LoadGrid(settings,Conv::C1P2);
    //else {
    //    convolution.GenerateGrid(pdfs,hoppet,Conv::C1P2);
    //    convolution.SaveGrid(settings,Conv::C1P2);
    //}
    if(Calc::CheckGrid(settings,Conv::C2)) convolution.LoadGrid(settings,Conv::C2);
    else {
        convolution.GenerateGrid(pdfs,hoppet,Conv::C2);
        convolution.SaveGrid(settings,Conv::C2);
    }
    //if(Calc::CheckGrid(settings,Conv::C2P1)) convolution.LoadGrid(settings,Conv::C2P1);
    //else {
    //    convolution.GenerateGrid(pdfs,hoppet,Conv::C2P1);
    //    convolution.SaveGrid(settings,Conv::C2P1);
    //}
    if(Calc::CheckGrid(settings,Conv::C)) convolution.LoadGrid(settings,Conv::C);
    else {
        convolution.GenerateGrid(pdfs,hoppet,Conv::C);
        convolution.SaveGrid(settings,Conv::C);
    }

    delete pool;
    std::cout << process->pdf->Apdf(2,1.13975E-2,91.18)+convolution.GetConv(2,1.13975E-2,91.18,Conv::C1)*process->pdf->Alpi(91.18)+convolution.GetConv(2,1.13975E-2,91.18,Conv::C2)*pow(process->pdf->Alpi(91.18),2) << std::endl;
    std::cout << convolution.GetConv(2,1.13975E-2,91.18,Conv::C) << std::endl;
    return 0;
}
