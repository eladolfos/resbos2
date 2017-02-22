bin_PROGRAMS = resbos tests
lib_LTLIBRARIES = libParticle.la

resbos_SOURCES = Electroweak.cc Log.cc main.cc Process.cc ProcessFactory.cc Universal.cc Utility.cc Vegas.cc Pdf.cc Root.cc CT14Pdf.f Error.cc \
				 Resum.cc Pert.cc Asym.cc \
				 Process/DY.cc Process/Wpm.cc Process/H0.cc Process/HJ.cc Process/Wtb.cc Process/Diboson.cc \
				 Particle.cc ParticleDict.cc \
				 Fit.cc \
				 ConfigParser.cc PhaseSpace.cc Settings.cc \
				 CxFGrid.cc SudGrid.cc Crossing.cc Grid.cc LevinMethod.cc HoppetInterface.cc \
				 Splittings.cc

tests_SOURCES =  Electroweak.cc Log.cc tests/test.cc Process.cc ProcessFactory.cc Universal.cc Utility.cc Vegas.cc Pdf.cc Root.cc CT14Pdf.f Error.cc \
				 Resum.cc Pert.cc Asym.cc \
				 Process/DY.cc Process/Wpm.cc Process/H0.cc Process/HJ.cc Process/Wtb.cc Process/Diboson.cc \
				 Particle.cc ParticleDict.cc \
				 Fit.cc \
				 ConfigParser.cc PhaseSpace.cc Settings.cc \
				 CxFGrid.cc SudGrid.cc Crossing.cc Grid.cc LevinMethod.cc HoppetInterface.cc \
				 Splittings.cc

resbos_CFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@
resbos_CPPFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@
AM_LDFLAGS = @LHAPDF_LDFLAGS@

resbos_LDADD = @LHAPDF_LDFLAGS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit @HOPPET_LDFLAGS@
resbos_LDFLAGS = @LHAPDF_LDFLAGS@ @ROOTLIBS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit  @HOPPET_LDFLAGS@
resbos_CXXFLAGS = @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@ @HOPPET_CPPFLAGS@

libParticle_la_SOURCES = Particle.cc ParticleDict.cc
libParticle_la_CPPFLAGS = @ROOTCFLAGS@
libParticle_la_LDFLAGS = -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -version-info 0:0:0


tests_CFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@
tests_CPPFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@
AM_LDFLAGS = @LHAPDF_LDFLAGS@

tests_LDADD = @LHAPDF_LDFLAGS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit @HOPPET_LDFLAGS@
tests_LDFLAGS = @LHAPDF_LDFLAGS@ @ROOTLIBS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit  @HOPPET_LDFLAGS@
tests_CXXFLAGS = @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@ @HOPPET_CPPFLAGS@
