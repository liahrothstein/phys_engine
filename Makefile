# phys_engine — Makefile
# Сборка: ядро (статическая библиотека) + CLI + тесты.
# Зависимости: g++ >= 13 (C++20), make, python3 (генерация UI/плеера).
# Опционально ffmpeg для MP4.
#
# Работает на Linux/macOS и в MSYS2/MinGW (Windows). Рецепты не полагаются
# на sh: годятся и для /bin/sh MSYS2, и для cmd.exe (mingw32-make).
# На Windows: python3 обычно зовётся python, сокеты сервера — Winsock2
# (линкуется -lws2_32 автоматически), у бинарников суффикс .exe.
# Если Python в PATH под другим именем: make PY=python

PY ?= python3

ifeq ($(OS),Windows_NT)
  EXE   := .exe
  LDLIBS := -lws2_32   # Winsock2 для встроенного сервера (src/server.cpp)
  MKDIR  := $(PY) -c "import os,sys; os.makedirs(sys.argv[1],exist_ok=True)"
  RMDIR  := $(PY) -c "import shutil,sys; shutil.rmtree(sys.argv[1],ignore_errors=True)"
else
  EXE    :=
  LDLIBS :=
  MKDIR  := mkdir -p
  RMDIR  := rm -rf
endif

CXX      ?= g++
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra -Wpedantic -Wno-missing-field-initializers
INCLUDES  = -Iinclude -Ithird_party
BUILD    ?= build
BIN       ?= bin

SRC_CORE  = $(filter-out $(SRC_CLI),$(wildcard src/*.cpp))
SRC_CLI   = src/main.cpp
SRC_TESTS = $(wildcard tests/*.cpp)

LIB       = $(BUILD)/libphys.a
CLI       = $(BIN)/phys_engine$(EXE)
TESTS     = $(BUILD)/tests$(EXE)
UI_HDR    = $(BUILD)/ui_html.hpp   # HTML UI, вшитый в бинарник сервера
HDRS      = $(wildcard include/phys/*.hpp)  # ядро: правка → пересборка всего
OUT       ?= output
FPS       ?= 60

.PHONY: all clean test run check serve demo demo_video demo_clean fmt help

all: $(CLI)

# --- Каталоги (порядок: build до bin, чтобы не было двух правил для build) ---
$(BUILD):
	@$(MKDIR) $(BUILD)
$(BIN):
	@$(MKDIR) $(BIN)

# HTML UI → C++-заголовок (raw string literal); пересборка при изменении.
$(UI_HDR): tools/interactive.html | $(BUILD)
	$(PY) tools/embed_html.py $< $@

$(BUILD)/%.o: src/%.cpp $(UI_HDR) $(HDRS) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -I$(BUILD) -c $< -o $@

$(LIB): $(SRC_CORE:src/%.cpp=$(BUILD)/%.o) | $(BUILD)
	ar rcs $@ $^

# --- CLI ---
$(CLI): $(SRC_CLI) $(LIB) $(UI_HDR) | $(BIN)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -I$(BUILD) $< $(LIB) $(LDLIBS) -o $@

# --- Тесты (doctest, header-only) ---
$(TESTS): $(SRC_TESTS) $(LIB) | $(BUILD)
	$(CXX) $(CXXFLAGS) $(INCLUDES) $< $(LIB) $(LDLIBS) -o $@

test: $(TESTS)
	$(TESTS)

# Прогон сцены: make run SCENE=examples/oscillator.scene
run: $(CLI)
	$(CLI) $(SCENE)

# Полная проверка CI: сборка + тесты + smoke
check: all test
	@echo "=== check OK ==="

# --- Визуализируемые демо ---
# Двойная звезда: PNG-кадры + CSV в $(OUT)
demo: $(CLI)
	$(CLI) demo --outdir $(OUT)

# Видео из кадров (требует ffmpeg)
demo_video: demo
	ffmpeg -y -loglevel error -framerate $(FPS) -i $(OUT)/frame_%05d.png \
	  -c:v libx264 -pix_fmt yuv420p -crf 20 $(OUT)/binary_stars.mp4
	@echo "видео: $(OUT)/binary_stars.mp4"

# Интерактивная лаборатория: сервер + HTML UI в одном бинарнике.
# Печатает в консоль адрес (http://127.0.0.1:PORT) — открыть в браузере.
serve: $(CLI)
	$(CLI) serve

# RT-плеер: экспорт всех сцен в JSON + сборка самодостаточного HTML
# (tools/make_viewer.py, зависимости — только python). Открывается
# двойным кликом, работает офлайн, физика — та же, что в demo/MP4.
SCN_FILES = $(addprefix $(OUT)/rt/,$(addsuffix .json,$(SCENES)))
SCENES = uniform avg_speed accel decel uturn free_fall horiz_throw \
	net_force third_law hooke friction incline stack atwood elevator \
	gravitation orbit car_turn vert_circle \
	equilibrium force_balance moment levers fixed_pulley movable_pulley \
	incline_hold com_beam com_plate bent_rod pappus \
	snow_shoes hydro_pressure vessels press archimedes \
	float_block float_liquids float_conditions \
	momentum_basics impulse_force elastic_wall elastic_collision \
	inelastic_collision momentum_projection momentum_vector \
	work_force work_area power_motion kinetic_stop potential_gravity \
	energy_hill spring_gun efficiency_incline \
	gas_pressure gas_mkt_eq gas_temperature gas_isotherm gas_isobar \
	gas_isochor gas_dalton \
	td_capacity td_phases td_balance td_mech_heat \
	td_first_law td_adiabat td_cycle td_second \
	el_coulomb el_contact el_field el_uniform \
	el_energy el_battery el_sphere \
	dc_current dc_density dc_resistance dc_ohm \
	dc_series dc_parallel dc_full dc_batteries \
	dc_joule dc_balance dc_electrolysis dc_gas \
	dc_vacuum dc_meters \
	mg_ampere mg_coil mg_lorentz mg_field mg_wires \
	mg_flux mg_rod mg_rl mg_lenz \
	osc_harm osc_pendulum osc_spring osc_wave osc_lc \
	osc_ac osc_xc osc_trans osc_em \
	opt_light opt_young opt_grating opt_geom opt_lens \
	qn_sto_time qn_sto_vel qn_sto_mass qn_photon qn_photo qn_bohr \
	qn_nucleus qn_decay qn_react \
	angled_throw river_crossing circular stars oscillator ballistics

viewer: $(CLI)
	@$(MKDIR) $(OUT)/rt
	@set -e; for s in $(SCENES); do $(CLI) export $$s $(OUT)/rt/$$s.json; done
	$(PY) tools/make_viewer.py $(SCN_FILES) -o $(OUT)/rt/viewer.html
	@echo "плеер: $(OUT)/rt/viewer.html (открыть в браузере)"

demo_clean:
	@$(RMDIR) $(OUT)

clean: demo_clean
	@$(RMDIR) $(BUILD)
	@$(RMDIR) $(BIN)

help:
	@echo "Цели: all | test | run SCENE=... | check | serve | demo | demo_video | viewer | clean"
