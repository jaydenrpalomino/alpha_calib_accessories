ObjSuf        = o
SrcSuf        = cxx
ExeSuf        =
DllSuf        = so
OutPutOpt     = -o

ROOTCFLAGS    = $(shell root-config --cflags)
ROOTLIBS      = $(shell root-config --libs)
ROOTGLIBS     = $(shell root-config --glibs)

# Linux with egcs
CXX           = g++
# for verbose mode, turn on -Wall, else use -w
CXXFLAGS      = -O -Wall -fPIC
#CXXFLAGS      = -O -w -fPIC
LD            = g++
LDFLAGS       = -g -v
SOFLAGS       = -shared


CXXFLAGS     += $(ROOTCFLAGS)
LIBS          = $(ROOTLIBS) -lMinuit
GLIBS         = $(ROOTGLIBS) -lMinuit

#------------------------------------------------------------------------------

#INSERT     = new_multifit
INSERT     = new_singlefit
#INSERT      = get_yield
#INSERT     = text_to_root


PDFO       = $(INSERT).$(ObjSuf)
PDFS       = $(INSERT).$(SrcSuf)
PDF        = $(INSERT)$(ExeSuf)

OBJS          = $(PDFO) 

PROGRAMS      = $(PDF)

all:            $(PROGRAMS)

$(PDF):      	$(PDFO)
		$(LD) $(LDFLAGS) $(PDFO) $(LIBS) $(GLIBS) $(OutPutOpt) $(PDF)
		@echo "$(PDF) done"

clean:
		@rm -f $(OBJS) *Dict.* core

.SUFFIXES: .$(SrcSuf)

###


.$(SrcSuf).$(ObjSuf):
	$(CXX) $(CXXFLAGS) -c $<
