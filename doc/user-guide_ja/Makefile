###########################################################
#
# Makefile for compiling tex document (Japanese version)
#
###########################################################

# target file name
TEXNAME  = scale_dg_users_guide_ja

# directory of the English version, which shares the version number and the figures
EN_DIR   = ../user-guide

# commands to compile documents
LATEX    = platex
BIBTEX   = bibtex
DVIPDF   = dvipdfmx -p a4

VERSION_FILE = ../../model/atm_nonhydro3d/VERSION
VERFNAME = $(EN_DIR)/00_version.tex

SRCS = $(wildcard *.tex)


all: update_images pdf

pdf: $(TEXNAME).pdf

update_images:
	$(MAKE) -C $(EN_DIR) update_images

clean:
	rm -f *.dvi *.aux *.bbl *.blg *.log *.out *.toc

allclean: clean
	rm -f $(TEXNAME).pdf

$(TEXNAME).pdf: $(TEXNAME).dvi
	$(DVIPDF) $(TEXNAME)

$(TEXNAME).dvi: $(VERFNAME) $(SRCS) ../reference.bib
	$(LATEX)  $(TEXNAME)
	$(BIBTEX) $(TEXNAME)
	$(LATEX)  $(TEXNAME)
	$(LATEX)  $(TEXNAME)
	$(LATEX)  $(TEXNAME)

$(VERFNAME): $(EN_DIR)/00_version_template.tex $(VERSION_FILE)
	$(MAKE) -C $(@D) $(@F)

.PHONY : all pdf update_images clean allclean
