bin_PROGRAMS = resbos

resbos_SOURCES = main.cc ResBos2.cc Process.cc Utility.cc Vegas.cc Pdf.cc \
				 ConfigParser.cc Settings.cc HoppetInterface.cc \
				 Grid2D.cc ThreadPool.cc Convolution.cc Asymptotic.cc DeltaSigma.cc Resummation.cc Grid3D.cc \
				 Crossing.cc PhaseSpace.cc Variations.cc ProcessList.cc Electroweak.cc Total.cc GridIO.cc \
				 PeakFinder.cc

resbos_CFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@
resbos_CPPFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@
AM_LDFLAGS = @LHAPDF_LDFLAGS@ -fsanitize=thread

resbos_LDADD = @LHAPDF_LDFLAGS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit @HOPPET_LDFLAGS@
resbos_LDFLAGS = @LHAPDF_LDFLAGS@ @ROOTLIBS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit  @HOPPET_LDFLAGS@
resbos_CXXFLAGS = @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@ @HOPPET_CPPFLAGS@

