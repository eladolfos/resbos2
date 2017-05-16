#include "Process.hh"
#include "Settings.hh"
#include "GridGen.hh"

void GridGenMatched(Process *process, Settings *settings) {
    std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
    std::chrono::duration<double> elapsedTime;
    bool first = true;
    std::vector<Grid3D*> gridsAsym, gridsResum;
    for(int lto = 0; lto <=2; lto = lto+2) {
        // Generate C^(2)xFGrid to improve calculation speed for Asymptotic, Fixed Order, and Resummed Pieces
        if(process->NeedC2(lto)) {
            if(first) {
                first = false;
                std::cout << "Generating the C^(2)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
                start = std::chrono::system_clock::now();
                process -> InitC2xFGrid();
                end = std::chrono::system_clock::now();
                elapsedTime = end-start;
                std::cout << "C^(2)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
            }
            if (lto == 2) {
                std::cout << "Generating the C^(2)xP^(1)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
                start = std::chrono::system_clock::now();
                process -> InitC2xP1xFGrid();
                end = std::chrono::system_clock::now();
                elapsedTime = end-start;
                std::cout << "C^(2)xP^(1)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
            }
        }
        if(lto == 0) {
            // Generate CxFGrid to improve calculation speed later
            std::cout << "Generating the CxFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
            start = std::chrono::system_clock::now();
            process -> InitCxFGrid();
            end = std::chrono::system_clock::now();
            elapsedTime = end-start;
            std::cout << "CxFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
            exit(-1);
        }
        std::cout << "Generating the Grid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        start = std::chrono::system_clock::now();
        std::vector<Grid3D*> grids = process -> GenerateGrid(settings,lto);
        if(lto == 0) gridsResum = grids;
        if(lto == 2) gridsAsym = grids;
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "Grid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
    }
    std::cout << "Calculating matched grid. This may take a few minutes. Please wait..." << std::endl;
    start = std::chrono::system_clock::now();
    process -> MatchGrids(gridsResum, gridsAsym);
    end = std::chrono::system_clock::now();
    std::cout << std::endl;
    elapsedTime = end-start;
    std::cout << "Crossing point generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

    // Writing out matched grid if asked for
    if(settings -> GetSetting<bool>("SaveGrid")) process -> WriteMatched(settings);
}

void GridGenResum(Process *process, Settings *settings) {
    std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
    std::chrono::duration<double> elapsedTime;
    // Generate C^(2)xFGrid to improve calculation speed for Asymptotic, Fixed Order, and Resummed Pieces
    if(process->NeedC2(0)) {
        std::cout << "Generating the C^(2)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        start = std::chrono::system_clock::now();
        process -> InitC2xFGrid();
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "C^(2)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
    }
    // Generate CxFGrid to improve calculation speed later
    std::cout << "Generating the CxFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
    start = std::chrono::system_clock::now();
    process -> InitCxFGrid();
    end = std::chrono::system_clock::now();
    elapsedTime = end-start;
    std::cout << "CxFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
    process -> TestQt();
    exit(-1);
    std::cout << "Generating the Grid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
    start = std::chrono::system_clock::now();
    std::vector<Grid3D*> grids = process -> GenerateGrid(settings,0);
    end = std::chrono::system_clock::now();
    elapsedTime = end-start;
    std::cout << "Grid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

    process -> SetMatched(grids);

    // Writing out matched grid if asked for
    if(settings -> GetSetting<bool>("SaveGrid")) process -> WriteMatched(settings);
}

void GridGenAsym(Process *process, Settings *settings) {
    std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
    std::chrono::duration<double> elapsedTime;
    // Generate C^(2)xFGrid to improve calculation speed for Asymptotic, Fixed Order, and Resummed Pieces
    if(process->NeedC2(2)) {
        std::cout << "Generating the C^(2)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        start = std::chrono::system_clock::now();
        process -> InitC2xFGrid();
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "C^(2)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
        std::cout << "Generating the C^(2)xP^(1)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        start = std::chrono::system_clock::now();
        process -> InitC2xP1xFGrid();
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "C^(2)xP^(1)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
    }
    process -> testAsym();
    exit(-1);

    std::cout << "Generating the Grid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
    start = std::chrono::system_clock::now();
    std::vector<Grid3D*> grids = process -> GenerateGrid(settings,2);
    end = std::chrono::system_clock::now();
    elapsedTime = end-start;
    std::cout << "Grid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

    process -> SetMatched(grids);

    // Writing out matched grid if asked for
    if(settings -> GetSetting<bool>("SaveGrid")) process -> WriteMatched(settings);
}

void GridGenSingular(Process *process, Settings *settings) {
    std::chrono::time_point<std::chrono::system_clock> start, end; //used for calculating the time for each iteration
    std::chrono::duration<double> elapsedTime;
    // Generate C^(2)xFGrid to improve calculation speed for Asymptotic, Fixed Order, and Resummed Pieces
    if(process->NeedC2(1)) {
        std::cout << "Generating the C^(2)xFGrid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
        start = std::chrono::system_clock::now();
        process -> InitC2xFGrid();
        end = std::chrono::system_clock::now();
        elapsedTime = end-start;
        std::cout << "C^(2)xFGrid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;
    }
    std::cout << "Generating the Grid to improve calcution speed. This may take a few minutes. Please wait..." << std::endl;
    start = std::chrono::system_clock::now();
    std::vector<Grid3D*> grids = process -> GenerateGrid(settings,1);
    end = std::chrono::system_clock::now();
    elapsedTime = end-start;
    std::cout << "Grid generation complete. Took " << elapsedTime.count() << " seconds." << std::endl;

    process -> SetMatched(grids);

    // Writing out matched grid if asked for
    if(settings -> GetSetting<bool>("SaveGrid")) process -> WriteMatched(settings);
}
