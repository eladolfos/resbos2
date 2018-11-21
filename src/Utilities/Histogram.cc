#include "ResBos/Histogram.hh"

#include <fstream>
#include <stdexcept>
#include <algorithm>
#include <iostream>

Histogram::Histogram(const size_t& nbins, const double& lower, const double& upper, const std::string& name_, const std::string& path_) :
                    name{name_}, path{path_} {
    binedges.reserve(nbins+1);
    binvals.resize(nbins);
    double binsize = (upper-lower)/nbins;
    for(size_t i = 0; i <= nbins; ++i) {
        binedges.push_back(lower+i*binsize);
    }
}

Histogram::Histogram(const std::vector<double>& binedges_, const std::string& name_, const std::string& path_) : 
                    name{name_}, binedges{binedges_}, path{path_} {
    binvals.resize(binedges.size()-1);
    for(size_t i = 0; i < binvals.size(); ++i) {
        if(binedges[i]>binedges[i+1]) throw std::runtime_error("Bin edges must be in increasing order!");
        if(binedges[i]==binedges[i+1]) throw std::runtime_error("Bin edges must not be identical!");
    }
}

int Histogram::FindBin(const double& x) const {
    auto it = std::lower_bound(binedges.begin(),binedges.end(), x);
    if(it == binedges.end()) return -1;

    return std::distance(binedges.begin(),it);
}

void Histogram::Fill(const double& x, const double& wgt) {
    const int loc = FindBin(x);
    if(loc != -1) {
        binvals[loc] += wgt;
    }
}

void Histogram::Scale(const double& scale) {
    for(auto bin : binvals) {
        bin *= scale;
    }
}

void Histogram::Normalize(const double& norm) {
    Scale(norm/Integral());
}

double Histogram::Integral() const {
    double integral = 0;
    for(size_t i = 0; i < binvals.size(); ++i) {
        integral += binvals[i]*(binedges[i+1]-binedges[i]);
    }

    return integral;
}

double Histogram::Integral(const size_t& lower, const size_t& upper) const {
    double integral = 0;
    if(lower < binedges[0] || lower > upper) 
        throw std::runtime_error("Invalid range for histogram integration");
    if(upper > binedges[binedges.size()-1]) 
        throw std::runtime_error("Invalid range for histogram integration");
    for(size_t i = lower; i < upper; ++i) {
        integral += binvals[i]*(binedges[i+1]-binedges[i]);
    }

    return integral;
}

void Histogram::Save() const {
    std::cout << name << std::endl;
    std::cout << "bin edges:\t\tbin value:" << std::endl;
    for(size_t i = 0; i < binvals.size(); ++i) {
        std::cout << binedges[i] << "-" << binedges[i+1] << "\t\t" << binvals[i] << std::endl;
    }
}

void Histogram::Save(const std::string& filename) const {
    std::ofstream out(filename);
    out << name << std::endl;
    out << "bin edges:\t\tbin value:" << std::endl;
    for(size_t i = 0; i < binvals.size(); ++i) {
        out << binedges[i] << "-" << binedges[i+1] << "\t\t" << binvals[i] << std::endl;
    }
}

#ifdef HAVE_YODA

#include "YODA/WriterYODA.h"

YODAHistogram::YODAHistogram(const size_t& nbins, const double& lower, const double& upper, const std::string& name_, const std::string& path_) {
    name = name_;
    path = path_;
    histogram = YODA::Histo1D(nbins,lower,upper,path,name);
}

YODAHistogram::YODAHistogram(const std::vector<double>& binedges, const std::string& name_, const std::string& path_) {
    name = name_;
    path = path_;
    histogram = YODA::Histo1D(binedges,name,path);
}

void YODAHistogram::Fill(const double& x, const double& wgt) {
    histogram.fill(x,wgt);
}

void YODAHistogram::Scale(const double& scale) {
    histogram.scaleW(scale);
}

void YODAHistogram::Normalize(const double& norm) {
    histogram.normalize(norm);
}

double YODAHistogram::Integral() const {
    return histogram.integral();
}

double YODAHistogram::Integral(const size_t& low, const size_t& high) const {
    return histogram.integralRange(low,high);
}

void YODAHistogram::Save() const {
    std::string filename = path + name +".yoda";
    YODA::WriterYODA::write(filename,histogram);
}

void YODAHistogram::Save(const std::string& filename) const {
    std::string outfile = path + filename;
    YODA::WriterYODA::write(outfile,histogram);
}

#endif

#ifdef HAVE_ROOT

ROOTHistogram::ROOTHistogram(const size_t& nbins, const double& lower, const double& upper, const std::string& name, const std::string& path) {
    histogram = new TH1D(name.c_str(),"",nbins,lower,upper);
}

ROOTHistogram::ROOTHistogram(const std::vector<double>& binedges, const std::string& name, const std::string& path) {
    const size_t nbins = binedges.size();
    double bins[nbins];
    for(size_t i = 0; i < nbins; ++i) bins[i] = binedges[i];
    histogram = new TH1D(name.c_str(),"",nbins,bins);
}

void ROOTHistogram::Fill(const double& x, const double& wgt) {
    histogram -> Fill(x,wgt);
}

void ROOTHistogram::Scale(const double& scale) {
    histogram -> Scale(scale);
}

void ROOTHistogram::Normalize(const double& norm) {
    histogram -> Scale(norm/Integral());
}

double ROOTHistogram::Integral() const {
    return histogram -> Integral();
}

double ROOTHistogram::Integral(const size_t& low, const size_t& high) const {
    return histogram -> Integral(low,high);
}

void ROOTHistogram::Save() const {

}

void ROOTHistogram::Save(const std::string& filename) const {
    
}

#endif
