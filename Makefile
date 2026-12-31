# ==============================================================================
# earth — C++20 Application Makefile
# ==============================================================================

TARGET         := earth
CXX            := c++
STD            := -std=c++20
WARN           := -Wall -Wextra -Wpedantic

# External dependencies (add paths or flags here)
EXTRA_INCLUDES := lib lib/imgui
EXTRA_LIBDIRS  :=
LDLIBS         :=
CORE_PKG_DEPS  := libcurl zlib glm
GUI_PKG_DEPS   := sdl3 freetype2

# Project directories
SRC_DIR        := src
INC_DIR        := include
LIB_DIR        := lib
TEST_DIR       := tests
BUILD_ROOT     := build
OUT_ROOT       := output

# Build mode: release (default) | debug | san | tsan
MODE           ?= release

ifeq ($(MODE),debug)
    MODE_FLAGS := -O0 -g3 -DDEBUG
else ifeq ($(MODE),san)
    MODE_FLAGS := -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer
    MODE_LFLAGS := -fsanitize=address,undefined
else ifeq ($(MODE),tsan)
    MODE_FLAGS := -O1 -g -fsanitize=thread -fno-omit-frame-pointer
    MODE_LFLAGS := -fsanitize=thread
else
    MODE       := release
    MODE_FLAGS := -O3 -DNDEBUG
endif

# Auto-detect ccache if available
CCACHE         := $(shell command -v ccache 2>/dev/null)
CXX_CMD        := $(if $(CCACHE),$(CCACHE) $(CXX),$(CXX))

# Auto-discover all subdirectories in include/ and lib/
INC_DIRS       := $(shell find $(INC_DIR) -type d 2>/dev/null) $(EXTRA_INCLUDES)
LIB_DIRS       := $(shell find $(LIB_DIR) -type d 2>/dev/null) $(EXTRA_LIBDIRS)

# Fail loudly if pkg-config or any required package is missing
ifneq ($(MAKECMDGOALS),clean)
ifneq ($(MAKECMDGOALS),distclean)
ifneq ($(MAKECMDGOALS),help)
    $(foreach pkg,$(CORE_PKG_DEPS) $(GUI_PKG_DEPS),$(if $(shell pkg-config --exists $(pkg) && echo ok),,$(error Missing pkg-config dependency: $(pkg))))
endif
endif
endif

CORE_PKG_CFLAGS := $(if $(strip $(CORE_PKG_DEPS)),$(shell pkg-config --cflags $(CORE_PKG_DEPS)),)
CORE_PKG_LIBS   := $(if $(strip $(CORE_PKG_DEPS)),$(shell pkg-config --libs $(CORE_PKG_DEPS)),)
GUI_PKG_CFLAGS  := $(if $(strip $(GUI_PKG_DEPS)),$(shell pkg-config --cflags $(GUI_PKG_DEPS)),)
GUI_PKG_LIBS    := $(if $(strip $(GUI_PKG_DEPS)),$(shell pkg-config --libs $(GUI_PKG_DEPS)),)

CORE_INCLUDES   := $(addprefix -I,$(INC_DIRS)) $(CORE_PKG_CFLAGS)
INCLUDES        := $(CORE_INCLUDES) $(GUI_PKG_CFLAGS)
LDFLAGS         := $(addprefix -L,$(LIB_DIRS)) $(MODE_LFLAGS)
CORE_LIBS       := $(LDLIBS) $(CORE_PKG_LIBS)
LIBS            := $(CORE_LIBS) $(GUI_PKG_LIBS)

CXXFLAGS        := $(STD) $(WARN) $(MODE_FLAGS)

# Sources, objects, and dependencies (isolated per mode in build/<mode>/obj/)
SOURCES         := $(shell find $(SRC_DIR) -type f -name '*.cpp' 2>/dev/null)
GUI_ONLY_SRCS   := $(SRC_DIR)/main.cpp \
                   $(SRC_DIR)/ui_overlay.cpp \
                   $(SRC_DIR)/hud.cpp \
                   $(SRC_DIR)/label_renderer.cpp \
                   $(SRC_DIR)/tile_atlas.cpp \
                   $(SRC_DIR)/tile_cache.cpp \
                   $(SRC_DIR)/tile_geometry.cpp \
                   $(SRC_DIR)/wind_particles.cpp \
                   $(SRC_DIR)/data_overlay.cpp
CLI_SRC         := $(SRC_DIR)/cli_main.cpp
CORE_SOURCES    := $(filter-out $(GUI_ONLY_SRCS) $(CLI_SRC),$(SOURCES))
GUI_SOURCES     := $(filter $(GUI_ONLY_SRCS),$(SOURCES))

IMGUI_DIR       := $(LIB_DIR)/imgui
IMGUI_SOURCES   := $(wildcard $(IMGUI_DIR)/*.cpp)

OBJ_DIR         := $(BUILD_ROOT)/$(MODE)/obj
OUT_DIR         := $(OUT_ROOT)/$(MODE)
BINARY          := $(OUT_DIR)/$(TARGET)
CLI_BINARY      := $(OUT_DIR)/$(TARGET)-cli
CORE_LIB        := $(BUILD_ROOT)/$(MODE)/libearth_core.a

CORE_OBJECTS    := $(patsubst $(SRC_DIR)/%.cpp,$(OBJ_DIR)/%.o,$(CORE_SOURCES))
GUI_OBJECTS     := $(patsubst $(SRC_DIR)/%.cpp,$(OBJ_DIR)/%.o,$(GUI_SOURCES))
IMGUI_OBJECTS   := $(patsubst $(IMGUI_DIR)/%.cpp,$(OBJ_DIR)/imgui/%.o,$(IMGUI_SOURCES))
DEPS            := $(CORE_OBJECTS:.o=.d) $(GUI_OBJECTS:.o=.d) $(IMGUI_OBJECTS:.o=.d)

# Tests
TEST_SOURCES    := $(filter-out $(TEST_DIR)/baseline_audit.cpp,$(shell find $(TEST_DIR) -type f -name '*.cpp' 2>/dev/null))
UNIT_TEST_SRCS  := $(wildcard \
                     $(TEST_DIR)/test_phase1_hardening.cpp \
                     $(TEST_DIR)/test_math_rigor.cpp \
                     $(TEST_DIR)/test_phase3_credibility.cpp \
                     $(TEST_DIR)/test_vws_and_hybrid.cpp \
                     $(TEST_DIR)/test_multifidelity_and_providers.cpp \
                     $(TEST_DIR)/test_data_layers.cpp \
                     $(TEST_DIR)/test_solar_pv_analysis.cpp \
                     $(TEST_DIR)/test_pressure_baseline.cpp \
                     $(TEST_DIR)/test_humidity_baseline.cpp \
                     $(TEST_DIR)/test_wind_vector_baseline.cpp \
                     $(TEST_DIR)/test_precip_baseline.cpp \
                     $(TEST_DIR)/test_cloud_baseline.cpp \
                     $(TEST_DIR)/test_kriging_pipeline.cpp \
                     $(TEST_DIR)/test_global_providers.cpp \
                     $(TEST_DIR)/test_forensic_physics.cpp \
                     $(TEST_DIR)/test_dynamical_baseline.cpp \
                     $(TEST_DIR)/test_dem_covariates.cpp \
                     $(TEST_DIR)/test_advection_geostrophic.cpp \
                     $(TEST_DIR)/test_station_calibration.cpp)
AUDIT_SRC       := $(TEST_DIR)/baseline_audit.cpp
AUDIT_BIN       := $(OUT_DIR)/baseline_audit

.PHONY: all cli debug release san tsan app run test test-unit audit compdb format info clean distclean help

all: $(BINARY) $(CLI_BINARY)

cli: $(CLI_BINARY)

debug:
	@$(MAKE) --no-print-directory MODE=debug all

release:
	@$(MAKE) --no-print-directory MODE=release all

san:
	@$(MAKE) --no-print-directory MODE=san all

tsan:
	@$(MAKE) --no-print-directory MODE=tsan all

$(CORE_LIB): $(CORE_OBJECTS)
	@mkdir -p $(dir $@)
	ar rcs $@ $(CORE_OBJECTS)

$(BINARY): $(GUI_OBJECTS) $(IMGUI_OBJECTS) $(CORE_LIB)
	@mkdir -p $(dir $@)
	$(CXX_CMD) $(CXXFLAGS) $(GUI_OBJECTS) $(IMGUI_OBJECTS) $(CORE_LIB) -o $@ $(LDFLAGS) $(LIBS)

$(CLI_BINARY): $(CLI_SRC) $(CORE_LIB)
	@mkdir -p $(dir $@)
	$(CXX_CMD) $(CXXFLAGS) $(CORE_INCLUDES) $(CLI_SRC) $(CORE_LIB) -o $@ $(LDFLAGS) $(CORE_LIBS)

$(CORE_OBJECTS): $(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	@mkdir -p $(dir $@)
	$(CXX_CMD) $(CXXFLAGS) $(CORE_INCLUDES) -MMD -MP -c $< -o $@

$(GUI_OBJECTS): $(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	@mkdir -p $(dir $@)
	$(CXX_CMD) $(CXXFLAGS) $(INCLUDES) -MMD -MP -c $< -o $@

$(OBJ_DIR)/imgui/%.o: $(IMGUI_DIR)/%.cpp
	@mkdir -p $(dir $@)
	$(CXX_CMD) $(CXXFLAGS) -w $(INCLUDES) -MMD -MP -c $< -o $@

run: $(BINARY)
	./$(BINARY) $(ARGS)

APP_BUNDLE     := $(OUT_DIR)/Earth.app
APP_ICON_SRC   := assets/app_icon.png
APP_ICONSET    := $(BUILD_ROOT)/$(MODE)/AppIcon.iconset

app: $(BINARY)
	@rm -rf "$(APP_BUNDLE)" "$(APP_ICONSET)"
	@mkdir -p "$(APP_BUNDLE)/Contents/MacOS" "$(APP_BUNDLE)/Contents/Resources" "$(APP_ICONSET)"
	@cp "$(BINARY)" "$(APP_BUNDLE)/Contents/MacOS/$(TARGET)"
	@if [ -f "$(APP_ICON_SRC)" ]; then \
		sips -z 16 16     "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_16x16.png" >/dev/null && \
		sips -z 32 32     "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_16x16@2x.png" >/dev/null && \
		sips -z 32 32     "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_32x32.png" >/dev/null && \
		sips -z 64 64     "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_32x32@2x.png" >/dev/null && \
		sips -z 128 128   "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_128x128.png" >/dev/null && \
		sips -z 256 256   "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_128x128@2x.png" >/dev/null && \
		sips -z 256 256   "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_256x256.png" >/dev/null && \
		sips -z 512 512   "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_256x256@2x.png" >/dev/null && \
		sips -z 512 512   "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_512x512.png" >/dev/null && \
		sips -z 1024 1024 "$(APP_ICON_SRC)" --out "$(APP_ICONSET)/icon_512x512@2x.png" >/dev/null && \
		iconutil -c icns "$(APP_ICONSET)" -o "$(APP_BUNDLE)/Contents/Resources/AppIcon.icns" && \
		cp "$(APP_ICON_SRC)" "$(APP_BUNDLE)/Contents/Resources/app_icon.png"; \
	fi
	@rm -rf "$(APP_BUNDLE)/Contents/Resources/assets" "$(APP_BUNDLE)/Contents/Resources/shaders" "$(APP_BUNDLE)/Contents/Resources/scripts"
	@cp -R assets "$(APP_BUNDLE)/Contents/Resources/assets"
	@cp -R shaders "$(APP_BUNDLE)/Contents/Resources/shaders"
	@cp -R scripts "$(APP_BUNDLE)/Contents/Resources/scripts"
	@printf '%s\n' \
		'<?xml version="1.0" encoding="UTF-8"?>' \
		'<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">' \
		'<plist version="1.0">' \
		'<dict>' \
		'  <key>CFBundleName</key><string>Earth</string>' \
		'  <key>CFBundleDisplayName</key><string>Earth</string>' \
		'  <key>CFBundleIdentifier</key><string>com.earth.app</string>' \
		'  <key>CFBundleVersion</key><string>1.0</string>' \
		'  <key>CFBundleShortVersionString</key><string>1.0</string>' \
		'  <key>CFBundlePackageType</key><string>APPL</string>' \
		'  <key>CFBundleExecutable</key><string>earth</string>' \
		'  <key>CFBundleIconFile</key><string>AppIcon</string>' \
		'  <key>NSHighResolutionCapable</key><true/>' \
		'</dict>' \
		'</plist>' > "$(APP_BUNDLE)/Contents/Info.plist"
	@echo "Built $(APP_BUNDLE)"

test-unit: $(CORE_LIB)
	@if [ -z "$(strip $(UNIT_TEST_SRCS))" ]; then \
		echo "No unit test files found in $(TEST_DIR)/"; \
	else \
		mkdir -p $(OUT_DIR); \
		for src in $(UNIT_TEST_SRCS); do \
			name=$$(basename $$src .cpp); \
			echo "=== Building & running $$name (unit) ==="; \
			$(CXX_CMD) $(CXXFLAGS) $(CORE_INCLUDES) $$src $(CORE_LIB) -o $(OUT_DIR)/$$name $(LDFLAGS) $(CORE_LIBS) && ./$(OUT_DIR)/$$name || exit 1; \
		done; \
	fi

NON_MAIN_GUI_OBJS := $(filter-out $(OBJ_DIR)/main.o,$(GUI_OBJECTS))

test: $(CORE_LIB) $(NON_MAIN_GUI_OBJS) $(IMGUI_OBJECTS)
	@if [ -z "$(strip $(TEST_SOURCES))" ]; then \
		echo "No test files found in $(TEST_DIR)/"; \
	else \
		mkdir -p $(OUT_DIR); \
		for src in $(TEST_SOURCES); do \
			name=$$(basename $$src .cpp); \
			echo "=== Building & running $$name ==="; \
			$(CXX_CMD) $(CXXFLAGS) $(INCLUDES) $$src $(NON_MAIN_GUI_OBJS) $(IMGUI_OBJECTS) $(CORE_LIB) -o $(OUT_DIR)/$$name $(LDFLAGS) $(LIBS) && ./$(OUT_DIR)/$$name || exit 1; \
		done; \
	fi

audit: $(CORE_LIB)
	@mkdir -p $(OUT_DIR)
	$(CXX_CMD) $(CXXFLAGS) $(CORE_INCLUDES) $(AUDIT_SRC) $(CORE_LIB) -o $(AUDIT_BIN) $(LDFLAGS) $(CORE_LIBS) && ./$(AUDIT_BIN)

compdb:
	compiledb -n make MODE=$(MODE)

format:
	@CF=$$(command -v clang-format 2>/dev/null || echo /opt/homebrew/opt/llvm/bin/clang-format); \
	find $(SRC_DIR) $(INC_DIR) $(TEST_DIR) -type f \( -name '*.cpp' -o -name '*.hpp' -o -name '*.h' \) 2>/dev/null | xargs $$CF -i

info:
	@echo "Target:   $(TARGET) (MODE=$(MODE))"
	@echo "Compiler: $(CXX_CMD)"
	@echo "CXXFLAGS: $(CXXFLAGS)"
	@echo "INCLUDES: $(INCLUDES)"
	@echo "LDFLAGS:  $(LDFLAGS)"
	@echo "LIBS:     $(LIBS)"
	@echo "CORE:     $(CORE_SOURCES)"
	@echo "GUI:      $(GUI_SOURCES)"
	@echo "BINARY:   $(BINARY)"

clean:
	rm -rf $(BUILD_ROOT) $(OUT_ROOT)

distclean: clean
	rm -f compile_commands.json

help:
	@echo "Targets:"
	@echo "  make [release]     Build release binary -> $(OUT_ROOT)/release/$(TARGET)"
	@echo "  make app           Build macOS .app bundle -> $(OUT_ROOT)/release/Earth.app"
	@echo "  make debug         Build debug binary   -> $(OUT_ROOT)/debug/$(TARGET)"
	@echo "  make san           Build ASan/UBSan     -> $(OUT_ROOT)/san/$(TARGET)"
	@echo "  make tsan          Build TSan           -> $(OUT_ROOT)/tsan/$(TARGET)"
	@echo "  make run [ARGS=..] Build and run (default: release; override with MODE=debug|san|tsan)"
	@echo "  make test-unit     Build and run offline core unit tests (links libearth_core.a)"
	@echo "  make test          Build and run all tests in $(TEST_DIR)/"
	@echo "  make compdb        Regenerate compile_commands.json via compiledb"
	@echo "  make format        Format all C++ files with clang-format"
	@echo "  make info          Print resolved compiler flags, includes, and sources"
	@echo "  make clean         Remove $(BUILD_ROOT)/ and $(OUT_ROOT)/"
	@echo "  make distclean     clean + remove compile_commands.json"

-include $(DEPS)
