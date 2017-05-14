bin_PROGRAMS = resbos
lib_LTLIBRARIES = libParticle.la

resbos_SOURCES = Electroweak.cc Log.cc main.cc Process.cc ProcessFactory.cc Universal.cc Utility.cc Vegas.cc Pdf.cc Root.cc CT14Pdf.f Error.cc \
				 Resum.cc Pert.cc Asym.cc \
				 Process/DY.cc Process/Wpm.cc Process/H0.cc Process/HJ.cc Process/Wtb.cc Process/Diboson.cc \
				 Particle.cc ParticleDict.cc \
				 Fit.cc \
				 ConfigParser.cc PhaseSpace.cc Settings.cc \
				 SudGrid.cc Crossing.cc Grid.cc LevinMethod.cc HoppetInterface.cc \
				 Splittings.cc NNLO.cc C2Coeff.cc Grid3D.cc Grid2D.cc GridGen.cc  Fit2.cc \
				 ThreadPool.cc

resbos_CFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@
resbos_CPPFLAGS = -O2 -std=c++11 @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@
AM_LDFLAGS = @LHAPDF_LDFLAGS@ -fsanitize=thread

resbos_LDADD = @LHAPDF_LDFLAGS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit @HOPPET_LDFLAGS@
resbos_LDFLAGS = @LHAPDF_LDFLAGS@ @ROOTLIBS@ -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -lMinuit  @HOPPET_LDFLAGS@
resbos_CXXFLAGS = @LHAPDF_CPPFLAGS@ @ROOTCFLAGS@ @HOPPET_CPPFLAGS@

libParticle_la_SOURCES = Particle.cc ParticleDict.cc
libParticle_la_CPPFLAGS = @ROOTCFLAGS@
libParticle_la_LDFLAGS = -L@ROOTLIBDIR@ @ROOTLIBS@ @ROOTAUXLIBS@ -version-info 0:0:0
