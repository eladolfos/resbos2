#include "SudGrid.hh"

double SudGrid::GetPoint(double Q, double qt, double y, int qOrder, int qtOrder, int yOrder) {
    std::vector<double> _Q(qOrder), _qt(qtOrder), Sud(qOrder), tmp1(qtOrder), _y(yOrder), tmp2(yOrder);
    std::cout << "here" << std::endl;

    Grid3D::iterator lowQ = sudGrid.lower_bound(Q);
    std::cout << "here0" << std::endl;
    if(lowQ == sudGrid.end()) --lowQ;
    if(lowQ == --sudGrid.end()) --lowQ;
    if(lowQ == sudGrid.begin()) ++lowQ;
    if(lowQ == ++sudGrid.begin()) ++lowQ;
    std::advance(lowQ,-qOrder/2-1);

    for(int i = 0; i < qOrder; i++) {
        ++lowQ;
        Grid2D::iterator lowQT = lowQ->second.lower_bound(qt);
    std::cout << "here1" << std::endl;
        if(lowQT == lowQ->second.end()) --lowQT;
        if(lowQT == --lowQ->second.end()) --lowQT;
        if(lowQT == lowQ->second.begin()) ++lowQT;
        if(lowQT == ++lowQ->second.begin()) ++lowQT;
        std::advance(lowQT,-qtOrder/2-1);

        for(int j = 0; j < qtOrder; j++) {
    std::cout << "here1" << std::endl;
            ++lowQT;
            std::cout << lowQT->second.size() << std::endl;
    std::cout << "here1" << std::endl;
            std::cout << lowQT -> second.begin()->second << std::endl;
            Grid1D::iterator lowY = lowQT->second.lower_bound(y);
    std::cout << "here2" << std::endl;
            if(lowY == lowQT->second.end()) --lowY;
            if(lowY == --lowQT->second.end()) --lowY;
            if(lowY == lowQT->second.begin()) ++lowY;
            if(lowY == ++lowQT->second.begin()) ++lowY;
            std::advance(lowY,-yOrder/2-1);

            for(int k = 0; k < yOrder; k++) {
                _y[k] = lowY -> first;
                tmp2[k] = lowY -> second;
            }

            tmp1[j] = Polint(_y,tmp2,yOrder,y);
            _qt[j] = lowQT->first;
        }
        Sud[i] = Polint(_qt,tmp1,qtOrder,qt);
        _Q[i] = lowQ->first;
    }
    return Polint(_Q,Sud,qOrder,Q);
}

double SudGrid::Polint(std::vector<double> _x, std::vector<double> _y, int n, double x) {
    int ns=0;
    double diff, dift, dif;
    diff = fabs(x-_x[0]);
    std::vector<double> c(n), d(n);
    for(int i = 0; i < n; i++) {
        if((dift=fabs(x-_x[i])) < dif) {
            ns=i;
            dif=dift;
        }
        c[i] = _y[i];
        d[i] = _y[i];
    }
    double y = _y[ns--];
    double ho,hp,w,den;
    for(int m = 1; m < n; m++) {
        for(int i = 0; i <= n-m-1; i++) {
            ho = _x[i]-x;
            hp = _x[i+m]-x;
            w = c[i+1]-d[i];
            if((den=ho-hp) == 0) throw std::runtime_error("CxFGrid: Error in interpolation routine");
            den = w/den;
            d[i] = hp*den;
            c[i] = ho*den;
        }
        y += (2*ns < (n-m) ? c[ns+1] : d[ns--]);
    }
    return y;
}

void SudGrid::CheckAccuracy(double Q, double qt, double y, double SudExact) {
    bInterp = std::abs(GetPoint(Q,qt,y,4,4,4)-SudExact) < acc;
}

void SudGrid::Event(double Q, double qt, double y, double SudExact) {
    currentEvent++;
    if(currentEvent == eventCheck) {
        CheckAccuracy(Q,qt,y,SudExact);
        if(!bInterp) eventCheck *= 2;
    }
    AddEntry(Q,qt,y,SudExact);
}
