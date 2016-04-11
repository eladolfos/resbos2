#include "settings.h"

void Settings::initialize(std::string filename)
{
  std::ifstream in;
  in.open(filename.c_str());
  
  SetDefaults();

  if(in.is_open())
  { 
    std::string var;
    
    while(!in.eof())
    {  
      GetNextLine(in, var);
      if(var.length() != 0)
        ParseLine(var);
    }
  }
  else
  {
    error(" File cannont be opened, check to make sure " + filename + " exists.", 3);
  }
}

void Settings::GetNextLine(std::ifstream& file, std::string& line)
{
  for(;;)
  {
    std::getline(file,line);

    if(file.good())
    {
      if(line.length() > 0 && line[0] != '#')
        break;
    }
    else
    {
      line.clear();
      break;
    }
  }
}

void Settings::SetDefaults()
{
  errorset=0;
}

void Settings::ParseLine(std::string& line)
{
  std::string tmp=line;
  std::transform(tmp.begin(), tmp.end(), tmp.begin(), toupper);
  
  if(tmp.find("=",0)==tmp.npos)
  {
    std::cout << " WARNING: INVALID LINE!!\n" << tmp << " WAS SKIPPED!\n" << std::endl;
    return;
  }
  if(tmp.find("#",0)!=tmp.npos)
  {
    tmp = tmp.substr(0,tmp.find("#",0));
  }
  
  tmp = tmp.substr(0, tmp.find("=",0));
  line = line.substr(tmp.length()+1, line.length());
  if(tmp == "W-GRID") wGrid = line;
  else if(tmp == "Y-GRID") yGrid = line;
  else if(tmp == "ITMAX1") itmax1 = atoi(line.c_str());
  else if(tmp == "NCALL1") ncall1 = atoi(line.c_str());
  else if(tmp == "ITMAX2") itmax2 = atoi(line.c_str());
  else if(tmp == "NCALL2") ncall2 = atoi(line.c_str());
  else if(tmp == "ISEED") iSeed = atoi(line.c_str());
  else if(tmp == "UNWEIGHT") iWgt = atoi(line.c_str());
  else if(tmp == "KFACP") iKFacP = atoi(line.c_str());
  else if(tmp == "KFACY") iKFacY = atoi(line.c_str());
  else if(tmp == "IYG") iYGrid = atoi(line.c_str());
  else if(tmp == "IMM") iMatchOut = atoi(line.c_str());
  else if(tmp == "PT1") pteCut = atof(line.c_str());
  else if(tmp == "Y1") yeCut = atof(line.c_str());
  else if(tmp == "DELR") delrCut = atof(line.c_str());
  else if(tmp == "PT2") ptnCut = atof(line.c_str());
  else if(tmp == "Y2") ynCut = atof(line.c_str());
  else if(tmp == "QMIN") ym12Min = atof(line.c_str());
  else if(tmp == "QMAX") ym12Max = atof(line.c_str());
  else if(tmp == "QTMIN") qtMin = atof(line.c_str());
  else if(tmp == "QTMAX") qtMax = atof(line.c_str());
  else if(tmp == "YWMIN") ywlCut = atof(line.c_str());
  else if(tmp == "YWMAX") ywuCut = atof(line.c_str());
  else if(tmp == "LUMNIOSITY") yLumi = atof(line.c_str());
  else if(tmp == "TOPMASS") xMTop = atof(line.c_str());
  else if(tmp == "HIGGSMASS") xMHiggs = atof(line.c_str());
  else if(tmp == "OUTPUT") output = line;
  else if(tmp == "QTSEP") qtVsep = atof(line.c_str());
  else if(tmp == "PDF") pdf = line;
  else if(tmp == "ERRORSET") errorset = atoi(line.c_str());
  else if(tmp == "PROCESS") iProc = atoi(line.c_str());
  else if(tmp == "SCALE") itScale = atoi(line.c_str());
  else if(tmp == "ACUT") aCut = atof(line.c_str());
  else if(tmp == "ISUB") iSub = atoi(line.c_str());
  else if(tmp == "IHQAPPROX") iHQApprox = atoi(line.c_str());
  else if(tmp == "HDECAYMODE") hDecayMode = line;
  else if(tmp == "HDECAY") decay = atoi(line.c_str());
  else if(tmp == "WMASS") xmwIn = atof(line.c_str());
  else if(tmp == "WWIDTH") gamwIn = atof(line.c_str());
}

