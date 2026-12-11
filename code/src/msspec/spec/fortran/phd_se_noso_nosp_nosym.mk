memalloc_src               := memalloc/dim_mod.f memalloc/modules.f memalloc/allocation.f 
cluster_gen_src            := $(wildcard cluster_gen/*.f)
common_sub_src             := $(wildcard common_sub/*.f)
renormalization_src        := $(wildcard renormalization/*.f)
phd_se_noso_nosp_nosym_src := $(wildcard phd_se_noso_nosp_nosym/*.f)

SRCS   = $(memalloc_src) $(cluster_gen_src) $(common_sub_src) $(renormalization_src) $(phd_se_noso_nosp_nosym_src)
MAIN_F = phd_se_noso_nosp_nosym/main.f
SO     = _phd_se_noso_nosp_nosym.so

include ../../../options.mk

# Same optimisation per routine as in the edge-DP and parallel builds: the path and matrix routines with
# -O3 -march=native -ffast-math, every other routine with -O2 -ffast-math. No -fopenmp (no directives here).
HOT_SRCS := memalloc/modules.f $(addprefix phd_se_noso_nosp_nosym/,findpaths1.f findpaths2.f findpaths3.f \
  findpaths4.f findpaths5.f matdif.f pathop.f phddif_se.f do_main.f) common_sub/read_data.f common_sub/uj_sq.f
HOT_OBJS := $(addprefix $(BUILDDIR)/,$(patsubst %.f,%.o,$(HOT_SRCS)))
$(HOT_OBJS): GFORTRAN_FFLAGS := -O3 -march=native -ffast-math
$(filter-out $(HOT_OBJS),$(OBJS)): GFORTRAN_FFLAGS := -O2 -ffast-math
