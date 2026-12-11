from imports.RuntimeSupport import configure_diagnostics, install_exception_handler

if __name__ == "__main__":
    configure_diagnostics()
    install_exception_handler()

# Import the native WebView before Tk/AppKit startup when it is installed.
try:
    import tkwry as _plotly_webview_runtime
except ImportError:
    _plotly_webview_runtime = None

import tkinter as tk
from tkinter import ttk
from tkinter import messagebox  
from tkinter import filedialog
from tkinter import simpledialog
import matplotlib
# Plotly renders the embedded graphs; Matplotlib only supplies their models.
# Avoid starting a second macOS GUI backend through pyplot or user settings.
matplotlib.use("Agg")
from matplotlib.figure import Figure
from matplotlib import colormaps
from matplotlib.colors import TwoSlopeNorm
from imports.PlotlyCanvas import PlotlyNavigationToolbar as NavigationToolbar2Tk, export_plotly_canvases
import numpy as np
import pandas as pd
from pathlib import Path
import os
import logging
import sys
from datetime import datetime

from imports.TAExperiment import TAExperiment
from imports.SolitonTAExperimentSelfContained import SolitonTAExperimentSelfContained
from imports.SolventReference import SolventReferenceMixin
from imports.SpectralAxis import convert_spectral_axis, ev_to_wavelength, wavelength_to_ev
from imports.RuntimeSupport import FigureCanvasTkAgg, configure_diagnostics, make_dialog_modal
from imports.DataExport import save_ta_data
from scipy.signal import convolve

try:
    from scipy.optimize import least_squares
except ImportError:
    least_squares = None

try:
    from sdtfile import SdtFile
except ImportError:
    SdtFile = None

class PsTAAnalysisApp(SolventReferenceMixin, tk.Tk):
    """
    A Python tkinter application replicating the psTA Analysis Suite
    """ 
    def __init__(self):
        super().__init__()

        # Main App Window Setup
        self.title("psTA Analysis Suite (Python)")

        # This interface is designed primarily for a full-screen/maximized lab
        # workstation.  Keep a sensible minimum size for smaller monitors, then
        # maximize using the platform-specific mechanism where available.
        self.minsize(1280, 720)
        self._maximize_main_window()
        
        # Draggable dividers let users allocate space to controls and plots.
        self.grid_columnconfigure(0, weight=1)
        # Row 0: Main content
        self.grid_rowconfigure(0, weight=1)
        # Row 1: Status Bar
        self.grid_rowconfigure(1, weight=0)

        self.main_panes = tk.PanedWindow(
            self, orient=tk.HORIZONTAL, sashwidth=8, sashrelief=tk.RAISED,
            showhandle=True, opaqueresize=True, borderwidth=0,
        )
        self.main_panes.grid(row=0, column=0, sticky="nsew")

        # Create the Three Major Panels
        self.left_panel = ttk.Frame(self.main_panes, padding="10")
        self.middle_panel = ttk.Frame(self.main_panes, padding="10")
        self.right_panel = ttk.Frame(self.main_panes, padding="10")

        self.left_panel.pack_propagate(False)
        self.middle_panel.pack_propagate(False)
        self.right_panel.pack_propagate(False)

        # Keep each pane accessible, while allowing more space for any panel.
        self.main_panes.add(self.left_panel, width=280, minsize=180, stretch="always")
        self.main_panes.add(self.middle_panel, width=680, minsize=320, stretch="always")
        self.main_panes.add(self.right_panel, width=440, minsize=240, stretch="always")

        # Populate Each Panel 
        self._create_left_panel()
        self._create_middle_panel()
        self._create_right_panel()

        # Bottom Status Bar 
        self._create_status_bar()

        # Active transient-absorption matrix and its display coordinates.
        self.data = None
        self.wavelength = None
        self.times = None

        self.raw_data = None
        self.proc_data = None
        self.raw_dat = None
        self.proc_dat = None


        self.pipeline_type = None 

        # Optional spectral overlays shown on the Time-Domain Traces tab.
        # Each overlay stores the source CSV, scale factor, plotted line, and visibility state.
        self.time_trace_overlays = {
            "ground_state": {"label": "Ground State", "line": None, "data": None, "scale": None},
            "fluorescence": {"label": "Fluorescence", "line": None, "data": None, "scale": None},
        }

        self.protocol("WM_DELETE_WINDOW", self.on_closing)
        self.map_colorbar = None
        self._initialize_solvent_reference()

    def _maximize_main_window(self):
        """Open the lab interface maximized while retaining normal window controls."""
        # Windows/Tk commonly supports state("zoomed").  Many Linux Tk builds
        # use the -zoomed attribute instead.  The screen-size fallback still
        # gives a full-screen-oriented layout on other platforms.
        try:
            self.state("zoomed")
            return
        except tk.TclError:
            pass

        try:
            self.attributes("-zoomed", True)
            return
        except tk.TclError:
            pass

        try:
            width = self.winfo_screenwidth()
            height = self.winfo_screenheight()
            self.geometry(f"{width}x{height}+0+0")
        except tk.TclError:
            self.geometry("1600x900")

    

    def _create_left_panel(self):
        """Populates the Left Panel (Data Control & Processing)"""
        frame = self.left_panel
        
        # Section: Data I/O 
        data_io_frame = ttk.LabelFrame(frame, text="Data I/O", padding="10")
        data_io_frame.pack(fill='x', pady=5)

        ttk.Button(
            data_io_frame, text="Load psTA Data", command=self.load_data
        ).pack(fill='x', pady=2)

        ttk.Button(
            data_io_frame, text="Load TCSPC Decay", command=self.import_tcspc_decay).pack(fill='x', pady=2)
        
        
        #  Preprocessing 
        preproc_frame = ttk.LabelFrame(frame, text="Preprocessing", padding="10")
        preproc_frame.pack(fill='x', pady=5)

        # Background Correction controls (user input + run)
        ttk.Button(
            preproc_frame, text="Background Correction", command=self.background_correction
        ).pack(fill='x', pady=2)
        
        ttk.Button(
            preproc_frame, text="Dispersion Correction", command=self.dispersion_correction
        ).pack(fill='x', pady=2)


    def _create_plot_canvas(self, figure, parent, *, on_click=None):
        container = ttk.Frame(parent)
        canvas = FigureCanvasTkAgg(figure, master=container)
        if on_click is not None:
            canvas.mpl_connect("button_press_event", on_click)
        canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)
        canvas.container = container
        return canvas

    @staticmethod
    def _wrap_plot_controls(parent, groups):
        """Keep graph controls reachable when the center pane is narrowed."""
        layout = {"columns": None}
        def arrange(event):
            width = max(group.winfo_reqwidth() for group in groups) + 12
            columns = max(1, min(len(groups), event.width // max(width, 1)))
            if columns == layout["columns"]:
                return
            layout["columns"] = columns
            for index, group in enumerate(groups):
                group.grid(row=index // columns, column=index % columns,
                           sticky="w", padx=5, pady=2)
        parent.bind("<Configure>", arrange, add="+")

    def _create_middle_panel(self):
        """Populates the Middle Panel (Visualization & Diagnostics)"""
        frame = self.middle_panel

        # Shared graph controls.  Every spectral plot follows the same display
        # units and scale so changing one tab keeps the other tabs consistent.
        self.spectral_axis_mode_var = tk.StringVar(value="Wavelength (nm)")
        self.spectral_scale_var = tk.StringVar(value="Linear")
        self.time_scale_var = tk.StringVar(value="Linear")
        scale_choices = ["Linear", "Log", "Lin-log"]
        
        # Create the Tab Group (Notebook)
        self.tab_control = ttk.Notebook(frame)
        tab_control = self.tab_control
        
        # Tab Frames
        tab1 = ttk.Frame(tab_control, padding="10")
        tab2 = ttk.Frame(tab_control, padding="10")
        tab3 = ttk.Frame(tab_control, padding="10")
        tab4 = ttk.Frame(tab_control, padding="10")
        tab5 = ttk.Frame(tab_control, padding="10")
        self.tcspc_tab = tab5
        
        # Add tabs to the notebook
        tab_control.add(tab1, text='Time-Domain Traces')
        tab_control.add(tab4, text='Wavelength-Domain Traces')
        tab_control.add(tab2, text='2D Map View')
        tab_control.add(tab3, text='Fitting')
        tab_control.add(tab5, text='TCSPC Exponential Fit')
        
        # Make the notebook fill the middle panel
        tab_control.pack(expand=1, fill='both')
        tab_control.bind('<<NotebookTabChanged>>', self._on_middle_tab_changed)

        # Populate Tab 1: Time-Domain Traces 
        tab1_controls = ttk.Frame(tab1)
        tab1_controls.pack(fill='x', pady=5)

        ttk.Label(tab1_controls, text="Times (ps), comma-separated:").grid(row=0, column=0, sticky='w', padx=5, pady=2)
        self.time_slice_var = tk.StringVar(value="0.1, 1, 10, 100")
        ttk.Entry(tab1_controls, textvariable=self.time_slice_var, width=35).grid(row=0, column=1, sticky='w', padx=5, pady=2)
        ttk.Button(tab1_controls, text="Plot", command=self.plot_time_slices).grid(row=0, column=2, padx=2, pady=2)
        ttk.Button(
            tab1_controls, text="Clear",
            command=lambda: self._clear_slice_axis(
                self.ax_time, self.canvas_time,
                "Wavelength (nm)", "ΔA", "Time-Domain Traces"
            )
        ).grid(row=0, column=3, padx=2, pady=2)

        # New wavelength range controls for the time-domain traces plot only
        self.time_trace_range_label = ttk.Label(tab1_controls, text="Visible wavelength range (nm):")
        self.time_trace_range_label.grid(row=1, column=0, sticky='w', padx=5, pady=2)
        self.time_trace_wl_range_var = tk.StringVar(value="")
        ttk.Entry(tab1_controls, textvariable=self.time_trace_wl_range_var, width=35).grid(row=1, column=1, sticky='w', padx=5, pady=2)
        ttk.Button(tab1_controls, text="Apply Range", command=self.apply_time_trace_wavelength_range).grid(row=1, column=2, padx=2, pady=2)
        ttk.Button(tab1_controls, text="Reset Range", command=self.reset_time_trace_wavelength_range).grid(row=1, column=3, padx=2, pady=2)

        # Optional CSV overlays for ground-state and fluorescence spectra.
        # CSV headers expected: Wavelength (nm), Absorbance (AU), optional Std.Dev.
        ttk.Button(
            tab1_controls, text="Plot Ground State",
            command=lambda: self.plot_scaled_absorbance_overlay("ground_state")
        ).grid(row=2, column=0, padx=5, pady=6, sticky='w')
        ttk.Button(
            tab1_controls, text="Plot Fluorescence",
            command=lambda: self.plot_scaled_absorbance_overlay("fluorescence")
        ).grid(row=2, column=1, padx=5, pady=6, sticky='w')

        self.ground_state_visible_var = tk.BooleanVar(value=True)
        self.fluorescence_visible_var = tk.BooleanVar(value=True)
        self.ground_state_toggle = ttk.Checkbutton(
            tab1_controls, text="Show Ground State",
            variable=self.ground_state_visible_var,
            command=lambda: self.toggle_time_trace_overlay("ground_state"),
            state="disabled"
        )
        self.ground_state_toggle.grid(row=3, column=0, padx=5, pady=2, sticky='w')
        self.fluorescence_toggle = ttk.Checkbutton(
            tab1_controls, text="Show Fluorescence",
            variable=self.fluorescence_visible_var,
            command=lambda: self.toggle_time_trace_overlay("fluorescence"),
            state="disabled"
        )
        self.fluorescence_toggle.grid(row=3, column=1, padx=5, pady=2, sticky='w')

        ttk.Label(tab1_controls, text="Spectral axis:").grid(row=4, column=0, sticky="w", padx=5, pady=2)
        ttk.Combobox(
            tab1_controls,
            textvariable=self.spectral_axis_mode_var,
            values=["Energy (eV)", "Wavelength (nm)", "Pixel"],
            state="readonly",
            width=18,
        ).grid(row=4, column=1, sticky="w", padx=5, pady=2)
        ttk.Label(tab1_controls, text="Spectral scale:").grid(row=4, column=2, sticky="e", padx=5)
        ttk.Combobox(
            tab1_controls,
            textvariable=self.spectral_scale_var,
            values=scale_choices,
            state="readonly",
            width=10,
        ).grid(row=4, column=3, sticky="w", padx=2)

        tab1_controls.grid_columnconfigure(1, weight=1)

        self.fig_time = Figure(figsize=(5, 4), dpi=100)
        self.ax_time = self.fig_time.add_subplot(111)
        self.ax_time.set_title("Time-Domain Traces")
        self.ax_time.set_xlabel("Wavelength (nm)")
        self.ax_time.set_ylabel("ΔA")
        self.ax_time.grid(True)
        self.ax_time.text(
            0.5, 0.5, "Load data, then enter times above",
            ha='center', va='center', transform=self.ax_time.transAxes,
            fontsize=12, color='gray', alpha=0.5
        )
        self.canvas_time = self._create_plot_canvas(self.fig_time, tab1)
        self.canvas_time.draw()
        self.canvas_time.container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)


        # Populate Tab 2: Wavelength-domain Traces
        # Add controls
        tab4_controls = ttk.Frame(tab4)
        tab4_controls.pack(fill='x', pady=5)

        # --- Row 1: Wavelength Input ---
        row1 = ttk.Frame(tab4_controls)
        row1.pack(side='top', fill='x', pady=2)

        self.wavelength_input_label = ttk.Label(row1, text="Wavelengths (nm), comma-separated:")
        self.wavelength_input_label.pack(side='left', padx=5)
        self.wl_slice_var = tk.StringVar(value="500, 550, 600, 650")
        ttk.Entry(row1, textvariable=self.wl_slice_var, width=35).pack(side='left', padx=5)

        # --- Row 2: Average Range & Buttons ---
        row2 = ttk.Frame(tab4_controls)
        row2.pack(side='top', fill='x', pady=2)

        self.wl_avg_label = ttk.Label(row2, text="Average range (+/- nm):")
        self.wl_avg_label.pack(side='left', padx=5)
        self.wl_avg_range_var = tk.StringVar(value="0")
        ttk.Entry(row2, textvariable=self.wl_avg_range_var, width=8).pack(side='left', padx=5)
        
        ttk.Button(
            row2, text="Plot", command=self.plot_wavelength_slices
        ).pack(side='left', padx=10)
        
        ttk.Button(
            row2, text="Clear",
            command=lambda: self._clear_slice_axis(
                self.ax_wl, self.canvas_wl,
                "Time (ps)", "ΔA", "Wavelength-Domain Traces"
            )
        ).pack(side='left', padx=2)

        row3 = ttk.Frame(tab4_controls)
        row3.pack(side="top", fill="x", pady=2)
        ttk.Label(row3, text="Spectral axis:").pack(side="left", padx=5)
        ttk.Combobox(
            row3,
            textvariable=self.spectral_axis_mode_var,
            values=["Energy (eV)", "Wavelength (nm)", "Pixel"],
            state="readonly",
            width=18,
        ).pack(side="left", padx=5)
        ttk.Label(row3, text="Time scale:").pack(side="left", padx=(15, 5))
        ttk.Combobox(
            row3,
            textvariable=self.time_scale_var,
            values=scale_choices,
            state="readonly",
            width=10,
        ).pack(side="left", padx=5)

        self.fig_wl = Figure(figsize=(5, 4), dpi=100)
        self.ax_wl = self.fig_wl.add_subplot(111)
        self.ax_wl.set_title("Wavelength-Domain Traces")
        self.ax_wl.set_xlabel("Time (ps)")
        self.ax_wl.set_ylabel("ΔA")
        self.ax_wl.grid(True)
        self.ax_wl.text(
            0.5, 0.5, "Load data, then enter wavelengths above",
            ha='center', va='center', transform=self.ax_wl.transAxes,
            fontsize=12, color='gray', alpha=0.5
        )
        self.canvas_wl = self._create_plot_canvas(self.fig_wl, tab4)
        self.canvas_wl.draw()
        self.canvas_wl.container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)


        # Populate Tab 3: 2D Map View
    
        tab2_controls = ttk.Frame(tab2)
        tab2_controls.pack(fill='x', pady=5)

        # Min/Max clamp controls
        ttk.Label(tab2_controls, text="Min:").pack(side='left', padx=(5, 2))
        self.map_vmin_var = tk.StringVar(value="")
        self.map_vmin_entry = ttk.Entry(tab2_controls, textvariable=self.map_vmin_var, width=8)
        self.map_vmin_entry.pack(side='left', padx=(0, 5))

        ttk.Label(tab2_controls, text="Max:").pack(side='left', padx=(5, 2))
        self.map_vmax_var = tk.StringVar(value="")
        self.map_vmax_entry = ttk.Entry(tab2_controls, textvariable=self.map_vmax_var, width=8)
        self.map_vmax_entry.pack(side='left', padx=(0, 5))

        ttk.Button(
            tab2_controls, text="Apply", command=self.update_2d_map
        ).pack(side='left', padx=5)

        ttk.Button(
            tab2_controls, text="Reset", command=self.reset_map_clamp
        ).pack(side='left', padx=5)

        map_selection_controls = ttk.Frame(tab2)
        map_selection_controls.pack(fill="x", pady=(0, 3))
        self.colorbar_toggle_var = tk.BooleanVar(value=True)
        ttk.Checkbutton(
            map_selection_controls, text="Show Colorbar", variable=self.colorbar_toggle_var,
            command=self.update_2d_map
        ).pack(side='left', padx=5)
        ttk.Button(map_selection_controls, text="Plot selected slices",
                   command=self._plot_selected_map_slices).pack(side="left", padx=5)
        self._map_selection = None

        map_axis_controls = ttk.Frame(tab2)
        map_axis_controls.pack(fill="x", pady=(0, 4))
        groups = []
        for label, variable, values, width in (
            ("Spectral axis", self.spectral_axis_mode_var, ["Energy (eV)", "Wavelength (nm)", "Pixel"], 18),
            ("Spectral scale", self.spectral_scale_var, scale_choices, 10),
            ("Time scale", self.time_scale_var, scale_choices, 10),
        ):
            group = ttk.Frame(map_axis_controls)
            ttk.Label(group, text=label).pack(anchor="w")
            ttk.Combobox(group, textvariable=variable, values=values,
                         state="readonly", width=width).pack(fill="x")
            group.grid(row=0, column=len(groups), sticky="w", padx=5, pady=2)
            groups.append(group)
        self._wrap_plot_controls(map_axis_controls, groups)


        # Add Matplotlib Plot Canvas (UIAxes_Map)
        self.map_fig = Figure(figsize=(5, 4), dpi=100)
        self.map_ax = self.map_fig.add_subplot(111)
        self.map_ax.set_title("2D Map View (dat.TAmean)")
        self.map_ax.set_xlabel("Wavelength (nm)")
        self.map_ax.set_ylabel("Time (log scale)")
        self.map_ax.text(0.5, 0.5, "UIAxes_Map", horizontalalignment='center', verticalalignment='center', transform=self.map_ax.transAxes, fontsize=16, color='gray', alpha=0.5)

        self.canvas_tab2 = self._create_plot_canvas(self.map_fig, tab2, on_click=self._on_ta_map_click)
        self.canvas_tab2.draw()
        self.canvas_tab2.container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.spectral_axis_mode_var.trace_add("write", self._on_graph_axis_controls_changed)
        self.spectral_scale_var.trace_add("write", self._on_graph_axis_controls_changed)
        self.time_scale_var.trace_add("write", self._on_graph_axis_controls_changed)

        # Populate the Fitting tab with independent TA and TCSPC result charts.
        # A horizontal divider also lets users resize the two result charts.
        tab3_main_frame = tk.PanedWindow(
            tab3, orient=tk.VERTICAL, sashwidth=8, sashrelief=tk.RAISED,
            showhandle=True, opaqueresize=True, borderwidth=0,
        )
        tab3_main_frame.pack(fill=tk.BOTH, expand=True)
        
        # Top Plot: TA data
        self.fitting_ta_fig = Figure(dpi=100)
        self.fitting_ta_ax = self.fitting_ta_fig.add_subplot(111)
        self.fitting_ta_ax.set_title("Latest TA graph")
        self.fitting_ta_ax.set_ylabel("ΔA")
        self.fitting_ta_ax.grid(True)
        self.fitting_ta_ax.text(0.5, 0.5, "Graph TA data to populate this chart", horizontalalignment='center', verticalalignment='center', transform=self.fitting_ta_ax.transAxes, fontsize=12, color='gray', alpha=0.5)
        
        self.canvas_tab3_top = self._create_plot_canvas(self.fitting_ta_fig, tab3_main_frame)
        self.canvas_tab3_top.draw()
        tab3_main_frame.add(
            self.canvas_tab3_top.container, minsize=160, stretch="always",
        )

        # Bottom Plot: TCSPC
        self.fitting_tcspc_fig = Figure(dpi=100)
        self.fitting_tcspc_ax = self.fitting_tcspc_fig.add_subplot(111)
        self.fitting_tcspc_ax.set_title("Latest TCSPC graph")
        self.fitting_tcspc_ax.set_xlabel("Time (ns)")
        self.fitting_tcspc_ax.set_ylabel("Emission Intensity")
        self.fitting_tcspc_ax.grid(True)
        self.fitting_tcspc_ax.text(0.5, 0.5, "Graph TCSPC data to populate this chart", horizontalalignment='center', verticalalignment='center', transform=self.fitting_tcspc_ax.transAxes, fontsize=12, color='gray', alpha=0.5)
        
        self.canvas_tab3_bot = self._create_plot_canvas(self.fitting_tcspc_fig, tab3_main_frame)
        self.canvas_tab3_bot.draw()
        tab3_main_frame.add(
            self.canvas_tab3_bot.container, minsize=160, stretch="always",
        )


        # Populate Tab 5: TCSPC Exponential Fit
        # The standalone fitting workflow is embedded here so the user can load,
        # preview, fit, inspect residuals, and optionally save a report without
        # leaving the main lab interface.
        self.tcspc_decay_path = None
        self.tcspc_irf_path = None
        self.tcspc_decay_time_ns = None
        self.tcspc_decay_raw = None
        self.tcspc_irf_time_ns = None
        self.tcspc_irf_raw = None
        self.tcspc_fit_result = None
        self.tcspc_last_summary = "No fit has been run yet."

        self.tcspc_n_exp_var = tk.StringVar(value="1")
        self.tcspc_fit_start_var = tk.StringVar(value="")
        self.tcspc_fit_end_var = tk.StringVar(value="")
        self.tcspc_report_var = tk.BooleanVar(value=False)
        self.tcspc_estimate_vars = {}
        self.tcspc_fixed_vars = {}

        tcspc_controls = ttk.Frame(tab5)
        tcspc_controls.pack(fill='x', pady=(0, 6))
        tcspc_controls.grid_columnconfigure(0, weight=1)
        tcspc_controls.grid_columnconfigure(1, weight=1)

        ttk.Button(
            tcspc_controls,
            text="Import TCSPC Lifetime Decay",
            command=self.import_tcspc_decay,
        ).grid(row=0, column=0, sticky="ew", padx=(0, 4), pady=2)

        ttk.Button(
            tcspc_controls,
            text="Import TCSPC IRF",
            command=self.import_tcspc_irf,
        ).grid(row=0, column=1, sticky="ew", padx=(4, 0), pady=2)

        self.tcspc_decay_file_label = ttk.Label(
            tcspc_controls, text="Decay: not loaded", anchor="w"
        )
        self.tcspc_decay_file_label.grid(row=1, column=0, sticky="ew", padx=(0, 4), pady=2)

        self.tcspc_irf_file_label = ttk.Label(
            tcspc_controls, text="IRF: not loaded", anchor="w"
        )
        self.tcspc_irf_file_label.grid(row=1, column=1, sticky="ew", padx=(4, 0), pady=2)

        self.tcspc_fig = Figure(figsize=(6, 5), dpi=100)
        self.tcspc_ax = self.tcspc_fig.add_subplot(111)
        self._draw_tcspc_empty_plot()

        self.tcspc_canvas = self._create_plot_canvas(self.tcspc_fig, tab5)
        self.tcspc_canvas.draw()
        self.tcspc_canvas.container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

    def _create_right_panel(self):
        """Populates the Right Panel with a dynamic tab-specific top area and shared exports."""
        frame = self.right_panel

        # The top portion changes when the user switches tabs in the middle panel.
        self.right_dynamic_frame = ttk.Frame(frame)
        # Let tab-specific controls use the full height and width of the expanded
        # right panel.  This is especially useful for multi-exponential TCSPC fits.
        self.right_dynamic_frame.pack(fill='both', expand=True, pady=5, side='top')

        # Section: Export Options stays available for every middle-panel tab.
        export_frame = ttk.LabelFrame(frame, text="Export Options", padding="10")
        export_frame.pack(fill='x', pady=5, side='bottom')

        ttk.Button(
            export_frame, text="Save Processed TA Data", command=self.export_processed_ta_data
        ).pack(fill='x', pady=2)

        ttk.Button(
            export_frame, text="Save Current Graph(s) as PNG", command=self.export_current_graph_png
        ).pack(fill='x', pady=2)

        self._update_right_panel_for_active_tab()

    def export_processed_ta_data(self):
        if self.proc_dat is None:
            messagebox.showwarning("No TA Data", "Load TA data before exporting.", parent=self)
            return
        source = Path(str(getattr(self.proc_dat, "fileName", "TA"))).stem
        path = filedialog.asksaveasfilename(
            parent=self, title="Save processed TA matrix", initialfile=f"{source}_processed.mat",
            defaultextension=".mat",
            filetypes=[("MATLAB TA struct", "*.mat"), ("CSV matrix with axes", "*.csv")])
        if not path:
            return
        try:
            save_ta_data(path, self.proc_dat, self.pipeline_type,
                         soliton_has_energy_calibration=getattr(self, "soliton_has_energy_calibration", False))
            self._update_status(f"Processed TA data saved: {path}")
        except Exception as exc:
            logging.getLogger("LabInterface").exception("TA export failed")
            messagebox.showerror("Data Export Error", str(exc), parent=self)

    def _current_export_figures(self):
        active = self._active_middle_tab_text()
        names = {
            "Time-Domain Traces": ("fig_time",),
            "Wavelength-Domain Traces": ("fig_wl",),
            "2D Map View": ("map_fig",),
            "Fitting": ("fitting_ta_fig", "fitting_tcspc_fig"),
            "TCSPC Exponential Fit": ("tcspc_fig",),
        }
        return [getattr(self, name) for name in names.get(active, ())]

    def export_current_graph_png(self):
        figures = self._current_export_figures()
        if not figures:
            messagebox.showwarning("No Graph", "Select a tab containing a graph.", parent=self)
            return
        tab_name = self._active_middle_tab_text().lower().replace(" ", "_")
        path = filedialog.asksaveasfilename(
            parent=self, title="Save displayed graphs as PNG", initialfile=f"{tab_name}.png",
            defaultextension=".png", filetypes=[("PNG image", "*.png")])
        if not path:
            return
        try:
            self.update_idletasks()
            export_plotly_canvases(path, [figure.canvas for figure in figures],
                on_saved=lambda: self._update_status(f"Displayed Plotly graph(s) saved: {path}"),
                on_error=lambda error: messagebox.showerror("Graph Export Error", str(error), parent=self) if not getattr(self, "_closing", False) else None)
        except Exception as exc:
            logging.getLogger("LabInterface").exception("Graph export failed")
            messagebox.showerror("Graph Export Error", str(exc), parent=self)

    def _on_middle_tab_changed(self, event=None):
        if getattr(self, "_closing", False):
            return
        if hasattr(self, "right_dynamic_frame"):
            self._update_right_panel_for_active_tab()

        pending = getattr(self, "_layout_after_id", None)
        if pending is not None:
            self.after_cancel(pending)
        self._layout_after_id = self.after_idle(self._normalize_active_tab_layout)

    @staticmethod
    def _ev_to_nm(energy_ev):
        """Convert positive photon energies in eV to vacuum wavelength in nm."""
        return ev_to_wavelength(energy_ev)

    @staticmethod
    def _nm_to_ev(wavelength_nm):
        """Convert positive vacuum wavelengths in nm to photon energy in eV."""
        return wavelength_to_ev(wavelength_nm)

    def _wavelengths_to_current_spectral_axis(self, wavelengths_nm):
        """Convert overlay wavelengths to the spectral units currently displayed."""
        wavelengths = np.asarray(wavelengths_nm, dtype=float)
        _, _, kind = self._spectral_axis_metadata()
        if kind == "wavelength":
            return convert_spectral_axis(wavelengths, "wavelength", "wavelength")
        if kind == "energy":
            return self._nm_to_ev(wavelengths)

        native = np.asarray(getattr(self, "native_spectral_axis", []), dtype=float)
        pixels = np.asarray(getattr(self, "pixel_axis", []), dtype=float)
        native_kind = getattr(self, "native_spectral_kind", None)
        if native.size == 0 or native_kind == "pixel":
            return np.full(wavelengths.shape, np.nan)
        physical_values = wavelengths if native_kind == "wavelength" else self._nm_to_ev(wavelengths)
        order = np.argsort(native)
        # Reciprocal roundoff at an endpoint must not discard its detector
        # channel. Allow only floating-point noise, never spectral extrapolation.
        low, high = native[order[0]], native[order[-1]]
        tolerance = 8 * np.finfo(float).eps * max(abs(low), abs(high), 1.)
        near_axis = (physical_values >= low - tolerance) & (physical_values <= high + tolerance)
        physical_values = np.where(near_axis, np.clip(physical_values, low, high), physical_values)
        return np.interp(
            physical_values,
            native[order],
            pixels[order],
            left=np.nan,
            right=np.nan,
        )

    def _spectral_axis_metadata(self):
        mode = getattr(self, "spectral_axis_mode_var", None)
        mode = mode.get() if mode is not None else "Wavelength (nm)"
        if mode == "Energy (eV)":
            return "Energy", "eV", "energy"
        if mode == "Pixel":
            return "Pixel", "channel", "pixel"
        return "Wavelength", "nm", "wavelength"

    def _set_display_spectral_axis(self, requested_mode=None):
        """Build the plotted spectral axis from the loaded experiment's native axis."""
        if requested_mode is None:
            requested_mode = self.spectral_axis_mode_var.get()
        native_axis = np.asarray(getattr(self, "native_spectral_axis", []), dtype=float)
        native_kind = getattr(self, "native_spectral_kind", None)
        pixels = np.asarray(getattr(self, "pixel_axis", []), dtype=float)
        if native_axis.size == 0:
            return

        if requested_mode == "Pixel":
            display_axis = pixels
        elif requested_mode == "Energy (eV)":
            if native_kind == "energy":
                display_axis = convert_spectral_axis(native_axis, "energy", "energy")
            elif native_kind == "wavelength":
                display_axis = self._nm_to_ev(native_axis)
            else:
                raise ValueError(
                    "This Soliton import has no energy calibration. Enter A, E, T0 during import to use eV."
                )
        elif requested_mode == "Wavelength (nm)":
            if native_kind == "wavelength":
                display_axis = convert_spectral_axis(native_axis, "wavelength", "wavelength")
            elif native_kind == "energy":
                display_axis = self._ev_to_nm(native_axis)
            else:
                raise ValueError(
                    "This Soliton import has no energy calibration, so its pixels cannot be converted to wavelength."
                )
        else:
            raise ValueError(f"Unknown spectral-axis mode: {requested_mode}")

        if display_axis.size != self.data.shape[1] or not np.any(np.isfinite(display_axis)):
            raise ValueError("The converted spectral axis does not match the loaded TA matrix.")
        self.wavelength = display_axis

    def _update_spectral_control_labels(self):
        quantity, units, _ = self._spectral_axis_metadata()
        if hasattr(self, "time_trace_range_label"):
            self.time_trace_range_label.config(text=f"Visible {quantity.lower()} range ({units}):")
        if hasattr(self, "wavelength_input_label"):
            self.wavelength_input_label.config(text=f"{quantity} values ({units}), comma-separated:")
        if hasattr(self, "wl_avg_label"):
            self.wl_avg_label.config(text=f"Average range (+/- {units}):")

    def _set_default_spectral_inputs(self):
        axis = np.asarray(getattr(self, "wavelength", []), dtype=float)
        finite = np.sort(axis[np.isfinite(axis)])
        if finite.size == 0:
            return
        quantiles = np.unique(np.quantile(finite, [0.2, 0.4, 0.6, 0.8]))
        if hasattr(self, "wl_slice_var"):
            self.wl_slice_var.set(", ".join(f"{value:.4g}" for value in quantiles))
        if hasattr(self, "time_trace_wl_range_var"):
            self.time_trace_wl_range_var.set("")
        if hasattr(self, "wl_avg_range_var"):
            self.wl_avg_range_var.set("0")

    @staticmethod
    def _matplotlib_scale(scale_name):
        return {"Linear": "linear", "Log": "log", "Lin-log": "symlog"}.get(
            scale_name, "linear"
        )

    def _apply_selected_scale(self, axes, axis_name, scale_name, values):
        scale = self._matplotlib_scale(scale_name)
        setter = axes.set_xscale if axis_name == "x" else axes.set_yscale
        if scale == "symlog":
            finite = np.abs(np.asarray(values, dtype=float))
            finite = finite[np.isfinite(finite) & (finite > 0)]
            span = float(np.nanmax(finite)) if finite.size else 1.0
            linthresh = max(span * 1e-3, float(np.nanmin(finite)) if finite.size else 1e-3)
            setter("symlog", linthresh=linthresh)
        else:
            setter(scale)

    def _on_graph_axis_controls_changed(self, *unused):
        if getattr(self, "_updating_graph_axis_controls", False):
            return
        if getattr(self, "data", None) is None:
            self._update_spectral_control_labels()
            return

        previous_mode = getattr(self, "_last_spectral_axis_mode", None)
        requested_mode = self.spectral_axis_mode_var.get()
        try:
            self._set_display_spectral_axis(requested_mode)
        except ValueError as exc:
            messagebox.showerror("Spectral Axis", str(exc))
            if previous_mode:
                self._updating_graph_axis_controls = True
                self.spectral_axis_mode_var.set(previous_mode)
                self._updating_graph_axis_controls = False
            return

        mode_changed = requested_mode != previous_mode
        self._last_spectral_axis_mode = requested_mode
        self._update_spectral_control_labels()
        if mode_changed:
            self._set_default_spectral_inputs()

        self.update_2d_map()
        self.plot_time_slices()
        self.plot_wavelength_slices()
        if hasattr(self, "right_dynamic_frame"):
            self._update_right_panel_for_active_tab()

    def _normalize_active_tab_layout(self):
        self._layout_after_id = None
        if getattr(self, "_closing", False):
            return

        active_tab = self._active_middle_tab_text()
        canvas_groups = {
            "Time-Domain Traces": (self.canvas_time,),
            "Wavelength-Domain Traces": (self.canvas_wl,),
            "2D Map View": (self.canvas_tab2,),
            "Fitting": (self.canvas_tab3_top, self.canvas_tab3_bot),
            "TCSPC Exponential Fit": (self.tcspc_canvas,)
        }

        for canvas in canvas_groups.get(active_tab, ()):
            widget = canvas.get_tk_widget()
            width = max(widget.winfo_width(), 1)
            height = max(widget.winfo_height(), 1)
            widget.event_generate("<Configure>", width=width, height=height)
            canvas.draw_idle()

    def _active_middle_tab_text(self):
        """Return the current middle notebook tab label."""
        if not hasattr(self, "tab_control"):
            return "Fitting"
        selected = self.tab_control.select()
        if not selected:
            return "Fitting"
        return self.tab_control.tab(selected, "text")

    def _clear_right_dynamic_frame(self):
        """Remove the tab-specific widgets from the dynamic right-panel area."""
        for child in self.right_dynamic_frame.winfo_children():
            child.destroy()

    def _update_right_panel_for_active_tab(self):
        """Show fitting controls only on Fitting; otherwise show tab-specific graph range controls."""
        self._clear_right_dynamic_frame()
        active_tab = self._active_middle_tab_text()

        if active_tab == "TCSPC Exponential Fit":
            self._create_tcspc_right_controls(self.right_dynamic_frame)
        elif active_tab == "Fitting":
            self._create_fitting_right_controls(self.right_dynamic_frame)
        else:
            self._create_range_adjuster_right_controls(self.right_dynamic_frame, active_tab)

    def _populate_fitting_chart(
        self,
        source_ax,
        target_ax,
        target_figure,
        target_canvas,
        fallback_xlabel="",
    ):
        """Copy the visible line results from a graph into a Fitting-tab chart."""
        target_ax.cla()

        for source_line in source_ax.get_lines():
            if not source_line.get_visible() or source_line.get_gid() in ("lab-inspector", "lab-selection"):
                continue

            target_ax.plot(
                np.asarray(source_line.get_xdata()),
                np.asarray(source_line.get_ydata()),
                color=source_line.get_color(),
                linestyle=source_line.get_linestyle(),
                linewidth=source_line.get_linewidth(),
                marker=source_line.get_marker(),
                markersize=source_line.get_markersize(),
                alpha=source_line.get_alpha(),
                label=source_line.get_label(),
            )

        target_ax.set_title(source_ax.get_title())
        target_ax.set_xlabel(source_ax.get_xlabel() or fallback_xlabel)
        target_ax.set_ylabel(source_ax.get_ylabel())
        for axis_name in ("x", "y"):
            source_axis = getattr(source_ax, f"{axis_name}axis")
            target_set_scale = getattr(target_ax, f"set_{axis_name}scale")
            scale_name = getattr(source_ax, f"get_{axis_name}scale")()
            scale_options = {}
            transform = source_axis.get_transform()
            if scale_name == "symlog":
                scale_options = {
                    name: getattr(transform, name)
                    for name in ("base", "linthresh", "linscale")
                    if hasattr(transform, name)
                }
            elif scale_name == "log" and hasattr(transform, "base"):
                scale_options["base"] = transform.base
            target_set_scale(scale_name, **scale_options)
        target_ax.set_xlim(source_ax.get_xlim())
        target_ax.set_ylim(source_ax.get_ylim())
        target_ax.grid(True)

        handles, labels = target_ax.get_legend_handles_labels()
        visible_legend = [
            (handle, label)
            for handle, label in zip(handles, labels)
            if label and not label.startswith("_")
        ]
        if visible_legend:
            legend_handles, legend_labels = zip(*visible_legend)
            target_ax.legend(legend_handles, legend_labels, fontsize=8, framealpha=0.7)

        target_figure.tight_layout()
        target_canvas.draw_idle()

    def _update_fitting_ta_chart(self, source_ax):
        self._populate_fitting_chart(
            source_ax,
            self.fitting_ta_ax,
            self.fitting_ta_fig,
            self.canvas_tab3_top,
        )

    def _update_fitting_tcspc_chart(self):
        self._populate_fitting_chart(
            self.tcspc_ax,
            self.fitting_tcspc_ax,
            self.fitting_tcspc_fig,
            self.canvas_tab3_bot,
            fallback_xlabel="Time [ns]",
        )

    def _create_fitting_right_controls(self, parent):
        frame = ttk.LabelFrame(parent, text="Fit comparison", padding=12)
        frame.pack(fill="x", pady=5)
        ttk.Label(frame, text="This view shows your latest TA and TCSPC plots.\nFit the fluorescence decay in the TCSPC fitting tab.",
                  wraplength=280, justify="left").pack(fill="x", pady=6)
        ttk.Button(frame, text="Open TCSPC fitting", command=lambda: self.tab_control.select(self.tcspc_tab)).pack(fill="x", pady=6)

    def _create_tcspc_right_controls(self, parent):
        """Build controls used by the TCSPC Exponential Fit tab."""
        fit_frame = ttk.LabelFrame(parent, text="TCSPC Exponential Fit", padding="12")
        fit_frame.pack(fill='both', expand=True, pady=5)

        settings = ttk.Frame(fit_frame)
        settings.pack(fill='x', pady=(0, 6))
        settings.grid_columnconfigure(1, weight=1)

        ttk.Label(settings, text="Exponentials:").grid(row=0, column=0, sticky='w', pady=2)
        n_exp_spin = tk.Spinbox(
            settings,
            from_=1,
            to=6,
            width=6,
            textvariable=self.tcspc_n_exp_var,
            command=self._tcspc_n_exp_changed,
        )
        n_exp_spin.grid(row=0, column=1, sticky='w', padx=(6, 0), pady=2)
        n_exp_spin.bind("<Return>", self._tcspc_n_exp_changed)
        n_exp_spin.bind("<FocusOut>", self._tcspc_n_exp_changed)

        ttk.Label(settings, text="Fit start (ns):").grid(row=1, column=0, sticky='w', pady=2)
        ttk.Entry(settings, textvariable=self.tcspc_fit_start_var, width=12).grid(
            row=1, column=1, sticky='ew', padx=(6, 0), pady=2
        )
        ttk.Label(settings, text="Fit end (ns):").grid(row=2, column=0, sticky='w', pady=2)
        ttk.Entry(settings, textvariable=self.tcspc_fit_end_var, width=12).grid(
            row=2, column=1, sticky='ew', padx=(6, 0), pady=2
        )
        ttk.Label(
            settings,
            text="Blank start = first non-zero decay; blank end = final point.",
            wraplength=390,
        ).grid(row=3, column=0, columnspan=2, sticky='w', pady=(2, 6))

        try:
            n_exp = self._get_tcspc_n_exponentials()
        except ValueError:
            n_exp = 1
            self.tcspc_n_exp_var.set("1")

        self._ensure_tcspc_parameter_vars(n_exp)

        estimates_frame = ttk.LabelFrame(
            fit_frame, text="Initial Numeric Estimates", padding="8"
        )
        estimates_frame.pack(fill='x', pady=6)
        estimates_frame.grid_columnconfigure(0, weight=2, minsize=135)
        estimates_frame.grid_columnconfigure(1, weight=2, minsize=115)
        estimates_frame.grid_columnconfigure(2, weight=0, minsize=55)
        estimates_frame.grid_columnconfigure(3, weight=1, minsize=75)

        ttk.Label(
            estimates_frame,
            text=(
                "Enter the starting numeric value for every fit parameter below. "
                "These values are passed directly to the optimizer when you click "
                "Perform TCSPC Fit. Check Fixed to hold a value constant."
            ),
            wraplength=400,
            justify='left',
        ).grid(row=0, column=0, columnspan=4, sticky='ew', pady=(0, 8))

        ttk.Label(estimates_frame, text="Parameter").grid(row=1, column=0, sticky='w')
        ttk.Label(estimates_frame, text="Starting value").grid(row=1, column=1, sticky='w')
        ttk.Label(estimates_frame, text="Fixed").grid(row=1, column=2, sticky='w')
        ttk.Label(estimates_frame, text="Allowed").grid(row=1, column=3, sticky='w')

        for row, spec in enumerate(self._tcspc_parameter_specs(n_exp), start=2):
            key, label, allowed = spec
            ttk.Label(estimates_frame, text=label).grid(row=row, column=0, sticky='w', pady=3)
            entry = ttk.Entry(
                estimates_frame,
                textvariable=self.tcspc_estimate_vars[key],
                width=14,
                justify='right',
            )
            entry.grid(row=row, column=1, sticky='ew', padx=(6, 8), pady=3)
            ttk.Checkbutton(
                estimates_frame,
                variable=self.tcspc_fixed_vars[key],
            ).grid(row=row, column=2, sticky='w', padx=(2, 8), pady=3)
            ttk.Label(estimates_frame, text=allowed).grid(
                row=row, column=3, sticky='w', padx=(3, 0), pady=3
            )

        ttk.Button(
            fit_frame,
            text="Reset Estimates",
            command=self._reset_tcspc_initial_estimates,
        ).pack(fill='x', pady=(3, 2))

        ttk.Checkbutton(
            fit_frame,
            text="Generate/print FluoFit-style .dat report",
            variable=self.tcspc_report_var,
        ).pack(anchor='w', pady=(5, 2))

        ttk.Button(
            fit_frame,
            text="Perform TCSPC Fit",
            command=self.perform_tcspc_fit,
        ).pack(fill='x', pady=(6, 5))

        ttk.Label(fit_frame, text="Fit Results:").pack(anchor='w')
        self.tcspc_results_text = tk.Text(fit_frame, height=12, width=45, wrap='word')
        self.tcspc_results_text.insert('1.0', self.tcspc_last_summary)
        self.tcspc_results_text.config(state='disabled', bg='#f0f0f0')
        self.tcspc_results_text.pack(fill='x', expand=True, pady=5)

    def _tcspc_n_exp_changed(self, event=None):
        """Refresh parameter rows after the requested exponential count changes."""
        try:
            self._get_tcspc_n_exponentials()
        except ValueError:
            self.tcspc_n_exp_var.set("1")
        if self._active_middle_tab_text() == "TCSPC Exponential Fit":
            self.after_idle(self._update_right_panel_for_active_tab)

    def _get_tcspc_n_exponentials(self):
        try:
            n_exp = int(self.tcspc_n_exp_var.get().strip())
        except (ValueError, AttributeError):
            raise ValueError("Number of exponentials must be a whole number.")
        if n_exp < 1 or n_exp > 6:
            raise ValueError("Number of exponentials must be between 1 and 6.")
        return n_exp

    def _tcspc_parameter_specs(self, n_exponentials):
        specs = []
        for idx in range(1, n_exponentials + 1):
            specs.append((f"A{idx}", f"A{idx} [Cnts]", ">= 0"))
            specs.append((f"tau{idx}", f"tau{idx} [ns]", "0.01-100"))
        specs.extend([
            ("shift_irf_ns", "Shift IRF [ns]", "-5 to 5"),
            ("background_decay", "Decay bg [Cnts]", ">= 0"),
            ("background_irf", "IRF bg [Cnts]", ">= 0"),
        ])
        return specs

    def _tcspc_parameter_keys(self, n_exponentials):
        return [spec[0] for spec in self._tcspc_parameter_specs(n_exponentials)]

    def _ensure_tcspc_parameter_vars(self, n_exponentials):
        defaults = self._tcspc_default_initial_params(n_exponentials)
        keys = self._tcspc_parameter_keys(n_exponentials)
        for key, default in zip(keys, defaults):
            if key not in self.tcspc_estimate_vars:
                self.tcspc_estimate_vars[key] = tk.StringVar(value=f"{default:.6g}")
            if key not in self.tcspc_fixed_vars:
                self.tcspc_fixed_vars[key] = tk.BooleanVar(value=False)

    def _reset_tcspc_initial_estimates(self):
        try:
            n_exp = self._get_tcspc_n_exponentials()
        except ValueError as exc:
            messagebox.showerror("Invalid exponentials", str(exc), parent=self)
            return
        defaults = self._tcspc_default_initial_params(n_exp)
        self._ensure_tcspc_parameter_vars(n_exp)
        for key, value in zip(self._tcspc_parameter_keys(n_exp), defaults):
            self.tcspc_estimate_vars[key].set(f"{value:.6g}")
            self.tcspc_fixed_vars[key].set(False)
        if self._active_middle_tab_text() == "TCSPC Exponential Fit":
            self._update_right_panel_for_active_tab()

    def _tcspc_default_initial_params(self, n_exponentials):
        if self.tcspc_decay_raw is not None:
            try:
                decay, _ = self._tcspc_divide_nonzero_by_first_nonzero(
                    self.tcspc_decay_raw, "Decay"
                )
            except ValueError:
                decay = np.asarray([1.0])
        else:
            decay = np.asarray([1.0])
        return self._tcspc_make_initial_params(decay, n_exponentials)

    def import_tcspc_decay(self):
        self._import_tcspc_curve("decay")

    def import_tcspc_irf(self):
        self._import_tcspc_curve("irf")

    def _import_tcspc_curve(self, curve_type):
        """Load an SDT decay or IRF into the fitting tab and immediately preview it."""
        if SdtFile is None:
            messagebox.showerror(
                "Missing dependency",
                "TCSPC loading requires the 'sdtfile' package. Install it with: pip install sdtfile",
                parent=self,
            )
            return

        is_decay = curve_type == "decay"
        title = "Select TCSPC lifetime decay SDT file" if is_decay else "Select TCSPC IRF SDT file"
        path = filedialog.askopenfilename(
            parent=self,
            title=title,
            filetypes=[("SDT files", "*.sdt"), ("All files", "*")],
        )
        if not path:
            return

        try:
            time_ns, values = self._tcspc_load_sdt_decay(path, block=0)
            self._tcspc_divide_nonzero_by_first_nonzero(
                values, "Decay" if is_decay else "IRF"
            )
        except Exception as exc:
            messagebox.showerror("TCSPC import error", str(exc), parent=self)
            return

        if is_decay:
            self.tcspc_decay_path = path
            self.tcspc_decay_time_ns = time_ns
            self.tcspc_decay_raw = values
            self.tcspc_decay_file_label.config(text=f"Decay: {Path(path).name}")
            # Update generic amplitude guesses to the scale of the newly loaded decay.
            self._reset_tcspc_initial_estimates()
        else:
            self.tcspc_irf_path = path
            self.tcspc_irf_time_ns = time_ns
            self.tcspc_irf_raw = values
            self.tcspc_irf_file_label.config(text=f"IRF: {Path(path).name}")

        self.tcspc_fit_result = None
        self.tcspc_last_summary = "Data loaded. Configure estimates on the right, then perform the fit."
        self._set_tcspc_results_text(self.tcspc_last_summary)
        self._plot_tcspc_preview()
        self.status_label.config(
            text=f"Status: TCSPC {'decay' if is_decay else 'IRF'} loaded."
        )

    def _draw_tcspc_empty_plot(self):
        self.tcspc_fig.clear()
        self.tcspc_ax = self.tcspc_fig.add_subplot(111)
        self.tcspc_ax.set_title("TCSPC lifetime decay / IRF preview")
        self.tcspc_ax.set_xlabel("Time [ns]")
        self.tcspc_ax.set_ylabel("Normalized intensity")
        self.tcspc_ax.grid(True)
        self.tcspc_ax.text(
            0.5, 0.5,
            "Import a TCSPC lifetime decay and IRF above",
            ha='center', va='center', transform=self.tcspc_ax.transAxes,
            fontsize=11, color='gray', alpha=0.6,
        )
        self.tcspc_fig.tight_layout()

    def _plot_tcspc_preview(self):
        """Plot loaded data before fitting; residuals are added only after a fit."""
        self.tcspc_fig.clear()
        ax = self.tcspc_fig.add_subplot(111)
        self.tcspc_ax = ax

        plotted = False
        if self.tcspc_decay_raw is not None:
            decay, _ = self._tcspc_divide_nonzero_by_first_nonzero(
                self.tcspc_decay_raw, "Decay"
            )
            plotted |= self._plot_tcspc_normalized_trace(
                ax,
                self.tcspc_decay_time_ns,
                decay,
                '.', markersize=2.5, label="Lifetime decay",
            )

        if self.tcspc_irf_raw is not None:
            irf, _ = self._tcspc_divide_nonzero_by_first_nonzero(
                self.tcspc_irf_raw, "IRF"
            )
            plotted |= self._plot_tcspc_normalized_trace(
                ax,
                self.tcspc_irf_time_ns,
                irf,
                '-', linewidth=1.0, label="IRF",
            )

        ax.set_title("TCSPC data before fit")
        ax.set_xlabel("Time [ns]")
        ax.set_ylabel("Normalized intensity (≥ 1)")
        ax.set_yscale("log")
        ax.set_ylim(bottom=1.0)
        ax.grid(True)
        if plotted:
            ax.legend(fontsize=8)
        else:
            ax.text(
                0.5, 0.5, "Import TCSPC data above",
                ha='center', va='center', transform=ax.transAxes,
                color='gray', alpha=0.6,
            )
        self.tcspc_fig.tight_layout()
        self.tcspc_canvas.draw()
        self._update_fitting_tcspc_chart()

    def _plot_tcspc_fit_and_residuals(self, fit_result):
        """Add the fitted curve/chi-square and a residual plot below the main graph."""
        self.tcspc_fig.clear()
        grid = self.tcspc_fig.add_gridspec(2, 1, height_ratios=[3, 1], hspace=0.08)
        ax_fit = self.tcspc_fig.add_subplot(grid[0, 0])
        ax_res = self.tcspc_fig.add_subplot(grid[1, 0], sharex=ax_fit)
        self.tcspc_ax = ax_fit
        self.tcspc_residual_ax = ax_res

        time_ns = fit_result["time_ns"]
        decay = fit_result["decay"]
        irf = fit_result["irf"]
        model = fit_result["fit"]
        residuals = fit_result["residuals"]

        self._plot_tcspc_normalized_trace(
            ax_fit, time_ns, decay, '.', markersize=2.5, label="Decay"
        )
        self._plot_tcspc_normalized_trace(
            ax_fit, time_ns, irf, '-', linewidth=1.0, label="IRF"
        )
        self._plot_tcspc_normalized_trace(
            ax_fit, time_ns, model, '-', linewidth=1.3, label="Fitted model"
        )
        ax_fit.set_ylabel("Normalized intensity (≥ 1)")
        ax_fit.set_yscale("log")
        ax_fit.set_ylim(bottom=1.0)
        ax_fit.set_title(
            f"{fit_result['n_exponentials']}-exponential reconvolution fit | "
            f"Reduced chi-square = {fit_result['reduced_chi2']:.5f}"
        )
        ax_fit.grid(True)
        ax_fit.legend(fontsize=8)
        ax_fit.tick_params(labelbottom=False)

        parameter_lines = []
        for idx, (amplitude, tau_ns) in enumerate(
            zip(fit_result["amplitudes_counts"], fit_result["taus_ns"]), start=1
        ):
            parameter_lines.append(f"A{idx}={amplitude:.3g}, tau{idx}={tau_ns:.4g} ns")
        ax_fit.text(
            0.98, 0.97, "\n".join(parameter_lines),
            transform=ax_fit.transAxes, ha='right', va='top', fontsize=8,
            bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.8},
        )

        ax_res.plot(time_ns, residuals, linewidth=0.8)
        ax_res.axhline(0, linestyle='--', linewidth=0.8)
        ax_res.set_xlabel("Time [ns]")
        ax_res.set_ylabel("Residual")
        ax_res.grid(True)

        self.tcspc_fig.subplots_adjust(left=.14, right=.98, top=.91, bottom=.14)
        self.tcspc_canvas.draw()
        self._update_fitting_tcspc_chart()

    def perform_tcspc_fit(self):
        """Validate right-panel settings, perform the reconvolution fit, and update plots."""
        if least_squares is None:
            messagebox.showerror(
                "Missing dependency",
                "TCSPC fitting requires SciPy. Install it with: pip install scipy",
                parent=self,
            )
            return
        if self.tcspc_decay_raw is None or self.tcspc_irf_raw is None:
            messagebox.showwarning(
                "Missing TCSPC data",
                "Import both the lifetime decay and the IRF before fitting.",
                parent=self,
            )
            return

        try:
            n_exp = self._get_tcspc_n_exponentials()
            self._ensure_tcspc_parameter_vars(n_exp)
            initial_params, fixed_params = self._read_tcspc_parameter_controls(n_exp)
            fit_start = self._parse_optional_float(self.tcspc_fit_start_var.get(), "Fit start")
            fit_end = self._parse_optional_float(self.tcspc_fit_end_var.get(), "Fit end")
            if fit_start is not None and fit_end is not None and fit_start > fit_end:
                raise ValueError("Fit start must be less than or equal to fit end.")
        except ValueError as exc:
            messagebox.showerror("TCSPC fit settings", str(exc), parent=self)
            return

        self.status_label.config(text="Status: Running TCSPC exponential fit...")
        self.update_idletasks()

        try:
            fit_result = self._fit_tcspc_multi_exp_reconv(
                n_exponentials=n_exp,
                fit_start_ns=fit_start,
                fit_end_ns=fit_end,
                initial_params=initial_params,
                fixed_params=fixed_params,
            )
            self.tcspc_fit_result = fit_result
            self.tcspc_last_summary = self._format_tcspc_fit_summary(fit_result)
            self._set_tcspc_results_text(self.tcspc_last_summary)
            self._plot_tcspc_fit_and_residuals(fit_result)

            report_path = None
            if self.tcspc_report_var.get():
                report_path = filedialog.asksaveasfilename(
                    parent=self,
                    title="Save TCSPC fit report",
                    defaultextension=".dat",
                    filetypes=[("DAT files", "*.dat"), ("All files", "*")],
                    initialfile=(
                        Path(self.tcspc_decay_path).stem
                        + f"_{n_exp}exp_fit.dat"
                    ),
                )
                if report_path:
                    self._write_tcspc_fluofit_style_dat(fit_result, report_path)

            status = f"Status: TCSPC fit complete (reduced chi-square {fit_result['reduced_chi2']:.5f})."
            if report_path:
                status += f" Report saved: {Path(report_path).name}."
            self.status_label.config(text=status)

        except Exception as exc:
            messagebox.showerror("TCSPC fit error", str(exc), parent=self)
            self.status_label.config(text="Status: TCSPC fit failed.")

    def _set_tcspc_results_text(self, text):
        widget = getattr(self, "tcspc_results_text", None)
        if widget is None or not widget.winfo_exists():
            return
        widget.config(state='normal')
        widget.delete('1.0', tk.END)
        widget.insert('1.0', text)
        widget.config(state='disabled')

    def _parse_optional_float(self, text, label):
        text = str(text).strip()
        if not text:
            return None
        try:
            value = float(text)
        except ValueError:
            raise ValueError(f"{label} must be numeric or blank.")
        if not np.isfinite(value):
            raise ValueError(f"{label} must be finite.")
        return value

    def _read_tcspc_parameter_controls(self, n_exponentials):
        keys = self._tcspc_parameter_keys(n_exponentials)
        values = []
        fixed = []
        for key in keys:
            text = self.tcspc_estimate_vars[key].get().strip()
            if not text:
                raise ValueError(f"Initial estimate for {key} is blank.")
            try:
                value = float(text)
            except ValueError:
                raise ValueError(f"Initial estimate for {key} must be numeric.")
            if not np.isfinite(value):
                raise ValueError(f"Initial estimate for {key} must be finite.")
            values.append(value)
            fixed.append(bool(self.tcspc_fixed_vars[key].get()))

        values = np.asarray(values, dtype=float)
        lower, upper = self._tcspc_make_bounds(n_exponentials)
        lower = np.asarray(lower, dtype=float)
        upper = np.asarray(upper, dtype=float)
        if np.any(values < lower) or np.any(values > upper):
            raise ValueError(
                "One or more initial estimates are outside the allowed ranges shown on the right."
            )
        return values, np.asarray(fixed, dtype=bool)

    def _tcspc_load_sdt_decay(self, path, block=0):
        """Load a decay and time axis from an SDT file, converting seconds to ns."""
        if SdtFile is None:
            raise RuntimeError("The sdtfile package is not installed.")
        with SdtFile(path) as sdt:
            data = np.asarray(sdt.data[block], dtype=float)
            time = np.asarray(sdt.times[block], dtype=float)

        if data.ndim == 1:
            decay = data
        else:
            decay = data.reshape(-1, data.shape[-1]).sum(axis=0)

        time = np.squeeze(time)
        if time.ndim != 1:
            raise ValueError("SDT time axis could not be reduced to one dimension.")
        if decay.size != time.size:
            raise ValueError("SDT decay length does not match its time axis.")
        if time.size < 2:
            raise ValueError("SDT data needs at least two time points.")

        if np.nanmax(time) < 1e-3:
            time_ns = time * 1e9
        else:
            time_ns = time
        return np.asarray(time_ns, dtype=float), np.asarray(decay, dtype=float)

    def _tcspc_shift_curve(self, values, shift_bins):
        x = np.arange(len(values), dtype=float)
        return np.interp(x - shift_bins, x, values, left=0.0, right=0.0)

    def _tcspc_unpack_multi_exp_params(self, params, n_exponentials):
        params = np.asarray(params, dtype=float)
        amplitudes = params[0 : 2 * n_exponentials : 2]
        taus_ns = params[1 : 2 * n_exponentials : 2]
        shift_irf_ns = params[2 * n_exponentials]
        background_decay = params[2 * n_exponentials + 1]
        background_irf = params[2 * n_exponentials + 2]
        return amplitudes, taus_ns, shift_irf_ns, background_decay, background_irf

    def _tcspc_reconvolved_multi_exp(self, params, time_ns, irf, dt, n_exponentials):
        amplitudes, taus_ns, shift_irf_ns, background_decay, background_irf = (
            self._tcspc_unpack_multi_exp_params(params, n_exponentials)
        )
        shift_bins = shift_irf_ns / dt
        shifted_irf = self._tcspc_shift_curve(irf + background_irf, shift_bins)

        t0 = time_ns[0]
        time_from_start = time_ns - t0
        pure_decay = np.zeros_like(time_ns, dtype=float)
        for amplitude, tau_ns in zip(amplitudes, taus_ns):
            pure_decay += amplitude * np.exp(-time_from_start / tau_ns)
        pure_decay[time_ns < t0] = 0.0

        # Auto selection uses FFT convolution for long histograms instead of
        # quadratic work on every optimizer evaluation.
        model = convolve(shifted_irf, pure_decay, mode="full", method="auto")[: len(time_ns)]
        irf_area = shifted_irf.sum()
        if irf_area > 0:
            model = model / irf_area
        return model + background_decay

    def _tcspc_poisson_residuals(self, params, time_ns, decay, irf, dt, fit_mask, n_exponentials):
        model = self._tcspc_reconvolved_multi_exp(params, time_ns, irf, dt, n_exponentials)
        sigma = np.sqrt(np.maximum(decay, 1.0))
        return (decay[fit_mask] - model[fit_mask]) / sigma[fit_mask]

    def _tcspc_expand_free_params(self, free_params, base_params, fixed_params):
        full_params = np.asarray(base_params, dtype=float).copy()
        fixed_params = np.asarray(fixed_params, dtype=bool)
        full_params[~fixed_params] = np.asarray(free_params, dtype=float)
        return full_params

    def _tcspc_masked_poisson_residuals(
        self, free_params, base_params, fixed_params,
        time_ns, decay, irf, dt, fit_mask, n_exponentials,
    ):
        full_params = self._tcspc_expand_free_params(free_params, base_params, fixed_params)
        return self._tcspc_poisson_residuals(
            full_params, time_ns, decay, irf, dt, fit_mask, n_exponentials
        )

    def _tcspc_make_initial_params(self, decay, n_exponentials):
        max_decay = float(np.nanmax(decay)) if np.size(decay) else 1.0
        if not np.isfinite(max_decay) or max_decay <= 0:
            max_decay = 1.0
        amplitude_guess = max_decay / max(n_exponentials, 1)
        if n_exponentials == 1:
            tau_guesses = np.asarray([5.5], dtype=float)
        else:
            tau_guesses = np.geomspace(0.5, 12.0, n_exponentials)

        params = []
        for tau_guess in tau_guesses:
            params.extend([amplitude_guess, float(tau_guess)])
        params.extend([-0.04, 0.0, 0.0])
        return np.asarray(params, dtype=float)

    def _tcspc_make_bounds(self, n_exponentials):
        lower_bounds = []
        upper_bounds = []
        for _ in range(n_exponentials):
            lower_bounds.extend([0.0, 0.01])
            upper_bounds.extend([np.inf, 100.0])
        lower_bounds.extend([-5.0, 0.0, 0.0])
        upper_bounds.extend([5.0, np.inf, np.inf])
        return lower_bounds, upper_bounds

    def _tcspc_divide_nonzero_by_first_nonzero(self, values, data_name="data"):
        values = np.asarray(values, dtype=float)
        nonzero_indices = np.flatnonzero(values != 0)
        if nonzero_indices.size == 0:
            raise ValueError(f"{data_name} contains no non-zero values.")
        first_nonzero = float(values[nonzero_indices[0]])
        normalized = np.where(values != 0, values / first_nonzero, values)
        return normalized, first_nonzero

    def _plot_tcspc_normalized_trace(self, ax, time_ns, intensity, *args, **kwargs):
        """Plot only finite TCSPC points at or above the log-scale minimum."""
        time_ns = np.asarray(time_ns, dtype=float)
        intensity = np.asarray(intensity, dtype=float)
        mask = np.isfinite(time_ns) & np.isfinite(intensity) & (intensity >= 1.0)
        if not np.any(mask):
            return False
        ax.plot(time_ns[mask], intensity[mask], *args, **kwargs)
        return True

    def _fit_tcspc_multi_exp_reconv(
        self,
        n_exponentials=1,
        fit_start_ns=None,
        fit_end_ns=None,
        initial_params=None,
        fixed_params=None,
    ):
        n_exponentials = int(n_exponentials)
        if n_exponentials < 1:
            raise ValueError("Number of exponentials must be at least 1.")

        time_ns = np.asarray(self.tcspc_decay_time_ns, dtype=float).copy()
        decay = np.asarray(self.tcspc_decay_raw, dtype=float).copy()
        irf_time_ns = np.asarray(self.tcspc_irf_time_ns, dtype=float).copy()
        irf = np.asarray(self.tcspc_irf_raw, dtype=float).copy()

        for label, axis, counts in (("Decay", time_ns, decay), ("IRF", irf_time_ns, irf)):
            if (axis.ndim != 1 or counts.shape != axis.shape or axis.size < 2
                    or not np.all(np.isfinite(axis)) or not np.all(np.isfinite(counts))
                    or np.any(counts < 0) or np.any(np.diff(axis) <= 0)):
                raise ValueError(f"{label} needs matching finite, increasing times and nonnegative counts.")
        spacing = np.diff(time_ns)
        if not np.allclose(spacing, spacing[0], rtol=1e-5, atol=1e-10):
            raise ValueError("TCSPC reconvolution requires evenly spaced decay times.")

        decay, decay_divisor = self._tcspc_divide_nonzero_by_first_nonzero(decay, "Decay")
        irf, irf_divisor = self._tcspc_divide_nonzero_by_first_nonzero(irf, "IRF")

        if len(irf_time_ns) != len(time_ns) or not np.allclose(irf_time_ns, time_ns):
            irf = np.interp(time_ns, irf_time_ns, irf, left=0.0, right=0.0)

        dt = float(np.median(np.diff(time_ns)))
        if not np.isfinite(dt) or dt <= 0:
            raise ValueError("TCSPC time axis must be strictly increasing with a positive spacing.")

        nonzero_decay_indices = np.flatnonzero(decay != 0)
        if nonzero_decay_indices.size == 0:
            raise ValueError("Decay contains no non-zero values, so a fit start cannot be determined.")
        first_nonzero_idx = int(nonzero_decay_indices[0])
        first_nonzero_ns = float(time_ns[first_nonzero_idx])

        if fit_start_ns is None:
            fit_start_ns = first_nonzero_ns
        if fit_end_ns is None:
            fit_end_ns = float(time_ns[-1])

        # Ignore normalized values below 10^0 so zero/low points do not enter the
        # logarithmic-display range or the nonlinear fit.
        fit_mask = (
            (time_ns >= fit_start_ns)
            & (time_ns <= fit_end_ns)
            & np.isfinite(decay)
            & (decay >= 1.0)
        )
        chi_square_mask = fit_mask & (time_ns >= first_nonzero_ns)
        if not np.any(fit_mask):
            raise ValueError("The selected fit range contains no TCSPC data points.")

        if initial_params is None:
            p0 = self._tcspc_make_initial_params(decay, n_exponentials)
        else:
            p0 = np.asarray(initial_params, dtype=float)
            expected = 2 * n_exponentials + 3
            if p0.size != expected:
                raise ValueError(
                    f"Expected {expected} initial parameters for {n_exponentials} exponentials, "
                    f"but received {p0.size}."
                )

        lower_bounds, upper_bounds = self._tcspc_make_bounds(n_exponentials)
        lower_bounds = np.asarray(lower_bounds, dtype=float)
        upper_bounds = np.asarray(upper_bounds, dtype=float)
        if np.any(p0 < lower_bounds) or np.any(p0 > upper_bounds):
            raise ValueError("One or more initial estimates are outside the allowed bounds.")

        if fixed_params is None:
            fixed_params = np.zeros_like(p0, dtype=bool)
        else:
            fixed_params = np.asarray(fixed_params, dtype=bool)
            if fixed_params.size != p0.size:
                raise ValueError(
                    f"Expected {p0.size} fixed/free flags, but received {fixed_params.size}."
                )

        free_mask = ~fixed_params
        free_p0 = p0[free_mask]
        free_lower = lower_bounds[free_mask]
        free_upper = upper_bounds[free_mask]

        if free_p0.size == 0:
            params = p0.copy()
            fit_success = True
            fit_message = "All parameters were fixed; no nonlinear optimization was run."
        else:
            result = least_squares(
                self._tcspc_masked_poisson_residuals,
                free_p0,
                bounds=(free_lower, free_upper),
                args=(p0, fixed_params, time_ns, decay, irf, dt, fit_mask, n_exponentials),
                loss="linear",
                max_nfev=2000,
                ftol=1e-6,
                xtol=1e-6,
            )
            params = self._tcspc_expand_free_params(result.x, p0, fixed_params)
            fit_success = bool(result.success)
            fit_message = str(result.message)

        amplitudes, taus_ns, shift_irf_ns, bg_decay, bg_irf = (
            self._tcspc_unpack_multi_exp_params(params, n_exponentials)
        )
        model = self._tcspc_reconvolved_multi_exp(params, time_ns, irf, dt, n_exponentials)

        full_mask = np.ones_like(time_ns, dtype=bool)
        residuals = self._tcspc_poisson_residuals(
            params, time_ns, decay, irf, dt, full_mask, n_exponentials
        )
        chi_residuals = self._tcspc_poisson_residuals(
            params, time_ns, decay, irf, dt, chi_square_mask, n_exponentials
        )
        n_fit_points = int(chi_square_mask.sum())
        n_params = int(np.sum(~fixed_params))
        reduced_chi2 = np.sum(chi_residuals ** 2) / max(n_fit_points - n_params, 1)

        amplitude_sum = float(np.sum(amplitudes))
        amplitude_fractions = (
            amplitudes / amplitude_sum if amplitude_sum > 0 else np.zeros_like(amplitudes)
        )
        intensity_weights_raw = amplitudes * taus_ns
        intensity_sum = float(np.sum(intensity_weights_raw))
        intensity_fractions = (
            intensity_weights_raw / intensity_sum
            if intensity_sum > 0 else np.zeros_like(intensity_weights_raw)
        )
        amplitude_weighted_lifetime = (
            float(np.sum(amplitudes * taus_ns) / amplitude_sum)
            if amplitude_sum > 0 else np.nan
        )
        intensity_weighted_lifetime = (
            float(np.sum(amplitudes * taus_ns ** 2) / np.sum(amplitudes * taus_ns))
            if np.sum(amplitudes * taus_ns) > 0 else np.nan
        )

        return {
            "time_ns": time_ns,
            "decay": decay,
            "irf": irf,
            "fit": model,
            "residuals": residuals,
            "fit_mask": fit_mask,
            "n_exponentials": n_exponentials,
            "initial_params": p0.copy(),
            "fixed_params": fixed_params.copy(),
            "free_params_count": int(np.sum(~fixed_params)),
            "amplitudes_counts": amplitudes,
            "taus_ns": taus_ns,
            "amplitude_fractions": amplitude_fractions,
            "intensity_fractions": intensity_fractions,
            "amplitude_weighted_lifetime_ns": amplitude_weighted_lifetime,
            "intensity_weighted_lifetime_ns": intensity_weighted_lifetime,
            "shift_irf_ns": shift_irf_ns,
            "background_decay_counts": bg_decay,
            "background_irf_counts": bg_irf,
            "reduced_chi2": float(reduced_chi2),
            "fitted_points": n_fit_points,
            "success": fit_success,
            "fit_message": fit_message,
            "decay_divisor": decay_divisor,
            "irf_divisor": irf_divisor,
        }

    def _format_tcspc_fit_summary(self, fit_result):
        lines = [
            f"{fit_result['n_exponentials']}-exponential fit",
            f"Reduced chi-square: {fit_result['reduced_chi2']:.5f}",
            f"Fitted points: {fit_result['fitted_points']}",
            f"Free parameters: {fit_result['free_params_count']}",
            "",
        ]
        for idx, (amplitude, tau_ns, amp_frac, int_frac) in enumerate(
            zip(
                fit_result["amplitudes_counts"],
                fit_result["taus_ns"],
                fit_result["amplitude_fractions"],
                fit_result["intensity_fractions"],
            ), start=1,
        ):
            lines.extend([
                f"A{idx}: {amplitude:.6g}",
                f"tau{idx}: {tau_ns:.6g} ns",
                f"Amplitude fraction: {100.0 * amp_frac:.2f}%",
                f"Intensity fraction: {100.0 * int_frac:.2f}%",
            ])
        lines.extend([
            "",
            f"IRF shift: {fit_result['shift_irf_ns']:.6g} ns",
            f"Decay background: {fit_result['background_decay_counts']:.6g}",
            f"IRF background: {fit_result['background_irf_counts']:.6g}",
            f"Amplitude-weighted lifetime: {fit_result['amplitude_weighted_lifetime_ns']:.6g} ns",
            f"Intensity-weighted lifetime: {fit_result['intensity_weighted_lifetime_ns']:.6g} ns",
        ])
        return "\n".join(lines)

    def _write_tcspc_fluofit_style_dat(self, fit_result, output_dat_path, title=None):
        """Write the integrated fit result using the standalone script's FluoFit-style layout."""
        time_ns = np.asarray(fit_result["time_ns"])
        decay = np.asarray(fit_result["decay"])
        irf = np.asarray(fit_result["irf"])
        model = np.asarray(fit_result["fit"])
        residuals = np.asarray(fit_result["residuals"])
        n_exp = int(fit_result["n_exponentials"])
        amplitudes = np.asarray(fit_result["amplitudes_counts"])
        taus_ns = np.asarray(fit_result["taus_ns"])
        amplitude_fractions = np.asarray(fit_result["amplitude_fractions"])
        intensity_fractions = np.asarray(fit_result["intensity_fractions"])
        fixed_params = np.asarray(fit_result.get("fixed_params", []), dtype=bool)

        decay_name = os.path.basename(self.tcspc_decay_path or "decay.sdt")
        irf_name = os.path.basename(self.tcspc_irf_path or "irf.sdt")
        if title is None:
            title = f"Python {n_exp}-exponential reconvolution fit"

        lines = [
            "PicoQuant FluoFit-style Python Export",
            f"Saved : {datetime.now().strftime('%m/%d/%Y %I:%M:%S %p')}",
            "",
            title,
            "",
            f"Model: Exp. [Reconv.] ({n_exp} Exponential Components)",
            "Plotted Data Set #0 Decay:",
            f'"{decay_name}" (0)',
            "Plotted Data Set #0 IRF:",
            f'"{irf_name}" (0)',
            f"X^2(reduced): {fit_result['reduced_chi2']:.4f} ; Fitted Data Points: {fit_result['fitted_points']}",
            "",
            "Data Set #0",
            "     Decay                 IRF                   Model Decay           Residuals",
            "     t[ns]     Intens.     t[ns]     Intens.     t[ns]     Intens.     t[ns]       diff.",
        ]

        for t, y, h, m, r in zip(time_ns, decay, irf, model, residuals):
            lines.append(
                f"{t:12.6f}{y:12.6f}{t:12.6f}{h:12.6f}"
                f"{t:12.6f}{m:12.6f}{t:12.6f}{r:12.6f}"
            )

        lines.extend([
            "",
            "Best Fit Parameters:",
            "",
            "Data Set #0",
            "Parameter              Value          Conf. Lower     Conf. Upper     Conf. Estimation",
        ])
        for idx, (amplitude, tau_ns) in enumerate(zip(amplitudes, taus_ns), start=1):
            amp_fixed = fixed_params.size and fixed_params[2 * (idx - 1)]
            tau_fixed = fixed_params.size and fixed_params[2 * (idx - 1) + 1]
            lines.append(
                f"A{idx} [Cnts]        {amplitude:14.5f}              ---            ---     "
                f"{'Fixed' if amp_fixed else 'Fitting'}"
            )
            lines.append(
                f"t{idx} [ns]          {tau_ns:14.5f}              ---            ---     "
                f"{'Fixed' if tau_fixed else 'Fitting'}"
            )

        shift_idx = 2 * n_exp
        lines.append(
            f"Bkgr. Dec [Cnts] {fit_result['background_decay_counts']:14.5f}              ---            ---     "
            f"{'Fixed' if fixed_params.size and fixed_params[shift_idx + 1] else 'Fitting'}"
        )
        lines.append(
            f"Bkgr. IRF [Cnts] {fit_result['background_irf_counts']:14.5f}              ---            ---     "
            f"{'Fixed' if fixed_params.size and fixed_params[shift_idx + 2] else 'Fitting'}"
        )
        lines.append(
            f"Shift IRF [ns]   {fit_result['shift_irf_ns']:14.5f}              ---            ---     "
            f"{'Fixed' if fixed_params.size and fixed_params[shift_idx] else 'Fitting'}"
        )

        lines.extend([
            "",
            "Average Lifetime:",
            f"tAv.1={fit_result['intensity_weighted_lifetime_ns']:.5f} ns (intensity weighted)",
            f"tAv.2={fit_result['amplitude_weighted_lifetime_ns']:.5f} ns (amplitude weighted)",
            "",
            "Fractional Intensities of the Positive Decay Components:",
        ])
        for idx, (tau_ns, fraction) in enumerate(zip(taus_ns, intensity_fractions), start=1):
            lines.append(f"t{idx} ({tau_ns:.5f} ns) : {100.0 * fraction:.2f}%")
        lines.extend(["", "Fractional Amplitudes of the Positive Decay Components:"])
        for idx, (tau_ns, fraction) in enumerate(zip(taus_ns, amplitude_fractions), start=1):
            lines.append(f"t{idx} ({tau_ns:.5f} ns) : {100.0 * fraction:.2f}%")

        lines.extend(["", "Fitted Decay and Exponential Components:"])
        component_header = "     Time [ns]" + "".join(
            f"      t{idx} [kCounts]" for idx in range(1, n_exp + 1)
        ) + "      Sum [kCounts]"
        lines.append(component_header)
        component_time = np.linspace(0.0, 22.0, 1000)
        components = [
            amplitude * np.exp(-component_time / tau_ns)
            for amplitude, tau_ns in zip(amplitudes, taus_ns)
        ]
        component_sum = np.sum(components, axis=0)
        for row_idx, t in enumerate(component_time):
            row = f"{t:12.5f}"
            for component in components:
                row += f"{component[row_idx] / 1000.0:16.8f}"
            row += f"{component_sum[row_idx] / 1000.0:16.8f}"
            lines.append(row)

        lines.extend(["", "Confidence Intervals:"])
        for idx in range(1, n_exp + 1):
            lines.append(f"A{idx} : [--- ; ---] Cnts")
            lines.append(f"t{idx} : [--- ; ---] ns")
        lines.append("Shift IRF : [--- ; ---] ns")
        lines.append("")

        with open(output_dat_path, "w", encoding="latin-1", newline="") as handle:
            handle.write("\r\n".join(lines))
        return output_dat_path

    def _create_range_adjuster_right_controls(self, parent, active_tab):
        """Create tab-specific numeric range inputs and a Re-graph button."""
        range_frame = ttk.LabelFrame(parent, text=f"{active_tab} Range Options", padding="10")
        range_frame.pack(fill='x', pady=5)

        ttk.Label(
            range_frame,
            text="Enter numeric Min/Max ranges, then click Re-graph to redraw the active graph with those limits.",
            wraplength=220
        ).pack(fill='x', pady=(0, 8))

        if not hasattr(self, "right_range_vars"):
            self.right_range_vars = {}
        if not hasattr(self, "right_range_values"):
            self.right_range_values = {}

        spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
        if active_tab == "Time-Domain Traces":
            range_specs = [
                (spectral_quantity, spectral_units, self._safe_axis_min(getattr(self, "wavelength", None), 1), self._safe_axis_max(getattr(self, "wavelength", None), 1000)),
                ("Signal", "ΔA", self._safe_data_min(-1.0), self._safe_data_max(1.0)),
            ]
        elif active_tab == "Wavelength-Domain Traces":
            range_specs = [
                ("Time", "ps", self._safe_axis_min(getattr(self, "times", None), 0), self._safe_axis_max(getattr(self, "times", None), 1000)),
                ("Signal", "ΔA", self._safe_data_min(-1.0), self._safe_data_max(1.0)),
            ]
        elif active_tab == "2D Map View":
            default_time_min = (
                self._safe_positive_axis_min(getattr(self, "times", None), 1)
                if self.time_scale_var.get() == "Log"
                else self._safe_axis_min(getattr(self, "times", None), -1)
            )
            range_specs = [
                (spectral_quantity, spectral_units, self._safe_axis_min(getattr(self, "wavelength", None), 1), self._safe_axis_max(getattr(self, "wavelength", None), 1000)),
                ("Time", "ps", default_time_min, self._safe_axis_max(getattr(self, "times", None), 1000)),
                ("Color", "ΔA", self._safe_data_min(-1.0), self._safe_data_max(1.0)),
            ]
        else:
            range_specs = []

        self.right_range_vars[active_tab] = {}
        saved_tab_values = self.right_range_values.get(active_tab, {})

        for label, units, default_min, default_max in range_specs:
            saved_min, saved_max = saved_tab_values.get(label, (default_min, default_max))
            min_var, max_var = self._add_numeric_range_inputs(
                range_frame,
                label=label,
                units=units,
                min_value=saved_min,
                max_value=saved_max
            )
            self.right_range_vars[active_tab][label] = {
                "min": min_var,
                "max": max_var,
                "units": units,
            }

        ttk.Button(
            range_frame,
            text="Re-graph",
            command=lambda tab=active_tab: self._right_panel_regraph_requested(tab)
        ).pack(fill='x', pady=(10, 2))

    def _add_numeric_range_inputs(self, parent, label, units, min_value, max_value):
        """Add one min/max numeric input row for a graph range."""
        row = ttk.Frame(parent)
        row.pack(fill='x', pady=4)
        row.grid_columnconfigure(1, weight=1)
        row.grid_columnconfigure(3, weight=1)

        min_var = tk.StringVar(value=f"{float(min_value):.4g}")
        max_var = tk.StringVar(value=f"{float(max_value):.4g}")

        ttk.Label(row, text=f"{label} ({units})").grid(row=0, column=0, columnspan=4, sticky='w')
        ttk.Label(row, text="Min").grid(row=1, column=0, sticky='w', padx=(0, 3), pady=2)
        ttk.Entry(row, textvariable=min_var, width=9).grid(row=1, column=1, sticky='ew', padx=(0, 6), pady=2)
        ttk.Label(row, text="Max").grid(row=1, column=2, sticky='w', padx=(0, 3), pady=2)
        ttk.Entry(row, textvariable=max_var, width=9).grid(row=1, column=3, sticky='ew', pady=2)

        return min_var, max_var

    def _right_panel_regraph_requested(self, active_tab):
        """Validate range fields and redraw the active graph with those ranges."""
        parsed_ranges = self._parse_right_panel_ranges(active_tab)
        if parsed_ranges is None:
            return

        if active_tab == "Time-Domain Traces":
            self._regraph_time_domain_from_right_panel(parsed_ranges)
        elif active_tab == "Wavelength-Domain Traces":
            self._regraph_wavelength_domain_from_right_panel(parsed_ranges)
        elif active_tab == "2D Map View":
            self._regraph_2d_map_from_right_panel(parsed_ranges)

    def _parse_right_panel_ranges(self, active_tab):
        """Return validated right-panel ranges as {label: (min, max, units)}."""
        tab_ranges = getattr(self, "right_range_vars", {}).get(active_tab, {})
        parsed_ranges = {}

        for label, spec in tab_ranges.items():
            try:
                min_value = float(spec["min"].get().strip())
                max_value = float(spec["max"].get().strip())
            except ValueError:
                messagebox.showerror(
                    "Input Error",
                    f"Invalid {label} range. Enter numeric Min and Max values."
                )
                return None

            if min_value == max_value:
                messagebox.showerror(
                    "Input Error",
                    f"Invalid {label} range. Min and Max cannot be the same value."
                )
                return None

            if not np.all(np.isfinite([min_value, max_value])):
                messagebox.showerror("Input Error", f"{label} limits must be finite.", parent=self)
                return None

            if min_value > max_value:
                min_value, max_value = max_value, min_value
                spec["min"].set(f"{min_value:.4g}")
                spec["max"].set(f"{max_value:.4g}")

            parsed_ranges[label] = (min_value, max_value, spec["units"])

        if not hasattr(self, "right_range_values"):
            self.right_range_values = {}
        self.right_range_values[active_tab] = {
            label: (values[0], values[1])
            for label, values in parsed_ranges.items()
        }

        return parsed_ranges

    def _set_axis_limits_from_right_ranges(self, ax, parsed_ranges, x_label, y_label=None):
        """Apply parsed right-panel x/y limits to an axes object."""
        if x_label in parsed_ranges:
            xmin, xmax, _ = parsed_ranges[x_label]
            ax.set_xlim(xmin, xmax)
        if y_label is not None and y_label in parsed_ranges:
            ymin, ymax, _ = parsed_ranges[y_label]
            ax.set_ylim(ymin, ymax)

    def _regraph_time_domain_from_right_panel(self, parsed_ranges):
        """Redraw Time-Domain Traces using right-panel wavelength and signal ranges."""
        if not hasattr(self, 'data') or self.data is None:
            messagebox.showwarning("No Data", "Load a data file first.")
            return

        spectral_quantity, _, _ = self._spectral_axis_metadata()
        if spectral_quantity in parsed_ranges:
            wl_min, wl_max, _ = parsed_ranges[spectral_quantity]
            # Reuse the existing tab-local range variable so overlays and the Plot button stay in sync.
            if hasattr(self, "time_trace_wl_range_var"):
                self.time_trace_wl_range_var.set(f"{wl_min:g}, {wl_max:g}")

        self.plot_time_slices()
        self._set_axis_limits_from_right_ranges(
            self.ax_time, parsed_ranges, x_label=spectral_quantity, y_label="Signal"
        )
        if "Signal" in parsed_ranges:
            signal_min, signal_max, _ = parsed_ranges["Signal"]
            self.time_trace_manual_signal_range = (signal_min, signal_max)
        self.fig_time.tight_layout()
        self.canvas_time.draw()
        self.status_label.config(text="Status: Time-domain traces re-graphed with right-panel ranges.")

    def _regraph_wavelength_domain_from_right_panel(self, parsed_ranges):
        """Redraw Wavelength-Domain Traces using right-panel time and signal ranges."""
        if not hasattr(self, 'data') or self.data is None:
            messagebox.showwarning("No Data", "Load a data file first.")
            return

        if (
            self.time_scale_var.get() == "Log"
            and "Time" in parsed_ranges
            and parsed_ranges["Time"][0] <= 0
        ):
            messagebox.showerror(
                "Input Error", "A logarithmic time axis requires a minimum time greater than zero."
            )
            return

        self.plot_wavelength_slices()
        self._set_axis_limits_from_right_ranges(
            self.ax_wl, parsed_ranges, x_label="Time", y_label="Signal"
        )
        self.fig_wl.tight_layout()
        self.canvas_wl.draw()
        self.status_label.config(text="Status: Wavelength-domain traces re-graphed with right-panel ranges.")

    def _regraph_2d_map_from_right_panel(self, parsed_ranges):
        """Redraw the 2D map using right-panel wavelength, time, and color ranges."""
        if not hasattr(self, 'data') or self.data is None:
            messagebox.showwarning("No Data", "Load a data file first.")
            return

        if "Color" in parsed_ranges:
            color_min, color_max, _ = parsed_ranges["Color"]
            self.map_vmin_var.set(f"{color_min:.4g}")
            self.map_vmax_var.set(f"{color_max:.4g}")

        spectral_quantity, _, _ = self._spectral_axis_metadata()
        if (
            self.time_scale_var.get() == "Log"
            and "Time" in parsed_ranges
            and parsed_ranges["Time"][0] <= 0
        ):
            messagebox.showerror(
                "Input Error",
                "A logarithmic time axis requires a minimum time greater than zero."
            )
            return
        if (
            self.spectral_scale_var.get() == "Log"
            and spectral_quantity in parsed_ranges
            and parsed_ranges[spectral_quantity][0] <= 0
        ):
            messagebox.showerror(
                "Input Error",
                f"A logarithmic {spectral_quantity.lower()} axis requires a positive minimum."
            )
            return

        self.update_2d_map()
        self._set_axis_limits_from_right_ranges(
            self.map_ax, parsed_ranges, x_label=spectral_quantity, y_label="Time"
        )
        self.map_fig.tight_layout()
        self.canvas_tab2.draw()
        self.status_label.config(text="Status: 2D map re-graphed with right-panel ranges.")

    def _safe_axis_min(self, axis, fallback):
        """Return a finite axis minimum or a fallback placeholder."""
        if axis is None:
            return fallback
        value = np.nanmin(axis)
        return float(value) if np.isfinite(value) else fallback

    def _safe_positive_axis_min(self, axis, fallback):
        """Return the smallest finite positive axis value or a fallback."""
        if axis is None:
            return fallback
        values = np.asarray(axis, dtype=float)
        positive_values = values[np.isfinite(values) & (values > 0)]
        return float(np.min(positive_values)) if positive_values.size else fallback

    def _safe_axis_max(self, axis, fallback):
        """Return a finite axis maximum or a fallback placeholder."""
        if axis is None:
            return fallback
        value = np.nanmax(axis)
        return float(value) if np.isfinite(value) else fallback

    def _safe_data_min(self, fallback):
        """Return a finite data minimum or a fallback placeholder."""
        data = getattr(self, "data", None)
        if data is None:
            return fallback
        finite_data = np.asarray(data, dtype=float)
        finite_data = finite_data[np.isfinite(finite_data)]
        return float(finite_data.min()) if finite_data.size else fallback

    def _safe_data_max(self, fallback):
        """Return a finite data maximum or a fallback placeholder."""
        data = getattr(self, "data", None)
        if data is None:
            return fallback
        finite_data = np.asarray(data, dtype=float)
        finite_data = finite_data[np.isfinite(finite_data)]
        return float(finite_data.max()) if finite_data.size else fallback


    def _create_status_bar(self):
        """Creates the bottom status bar"""
        status_bar_frame = ttk.Frame(self, relief='sunken', padding="2 5")
        status_bar_frame.grid(row=1, column=0, sticky='ew')
        
        self.status_label = ttk.Label(
            status_bar_frame, 
            text="Status: Ready. Load data to begin."
        )
        self.status_label.pack(side='left')
        
        self.progress_bar = ttk.Progressbar(
            status_bar_frame, 
            orient='horizontal', 
            length=200, 
            mode='indeterminate'
        )
        # self.progress_bar.pack(side='right', padx=10)
        # Uncomment above to show. We'll leave it hidden for now.

    def load_data(self):
        file_path = filedialog.askopenfilename(
            parent=self,
            title="Select psTA Data File",
            filetypes=[("All Files", "*")]
        )

        if not file_path:
            return

        self.status_label.config(text="Status: Running analysis...")
        self.update_idletasks()

        try:
            self.run_analysis(file_path)
            self.status_label.config(text="Status: Analysis complete.")
        except Exception as e:
            messagebox.showerror("Analysis Error", str(e))
            self.status_label.config(text="Status: Error during analysis.")

    def run_analysis(self, data_file):
        ext = Path(data_file).suffix.lower()

        if ext == ".json" or ext == "":
            self._run_original_python_pipeline(data_file)

        elif ext == ".txt" or ext == ".csv":
            self._run_new_txt_pipeline(data_file)

        else:
            raise ValueError(f"Unsupported file type: {ext}")
        

    def _get_working_dat(self):
        """Return the active Python experiment object, creating it if needed."""
        if self.proc_dat is None:
            self.proc_dat = self.raw_dat
        if self.proc_dat is None:
            raise ValueError("No data loaded.")
        return self.proc_dat


    def _run_original_python_pipeline(self, data_file):
        dat = TAExperiment(data_file)

        arr = np.asarray(dat.TAMean, dtype=float)
        if (arr.shape != (dat.times.size, dat.wavelengths.size)
                or dat.times.size < 2 or dat.wavelengths.size < 2
                or not np.all(np.isfinite(dat.times)) or not np.any(np.isfinite(arr))
                or np.unique(dat.wavelengths[np.isfinite(dat.wavelengths) & (dat.wavelengths > 0)]).size < 2):
            raise ValueError("The acquisition needs a valid TA matrix, delays and calibrated spectral channels.")
        self.pipeline_type = "original"

        # Keep untouched + working copies
        self.raw_dat = dat
        self.proc_dat = dat
        self.raw_data = arr.copy()
        self._reset_spectral_mode_on_pull = True
        self._pull_current_dat_arrays()
        self.update_2d_map()

    def _infer_energy_axis_from_txt(self, data_file, calibration_coefficients=None):
        """
        Build a Soliton probe axis matching the number of data channels.

        When A, E, and T0 calibration coefficients are supplied, use the
        calibration from the Soliton example: sqrt(E^2 - A/(pixel + T0)).
        Otherwise retain pixel/channel numbers rather than inventing an energy
        scale that could be scientifically misleading.
        """
        # Use the processing model's parser so CSV and whitespace channel counts agree.
        matrix = SolitonTAExperimentSelfContained._read_matrix(Path(data_file))

        # The Soliton text format uses the first column for time and the rest for data.
        n_pixels = matrix.shape[1] - 1
        if n_pixels <= 0:
            raise ValueError(f"Could not infer a valid energy axis from {data_file}")

        pixels = np.arange(1, n_pixels + 1, dtype=float)
        if calibration_coefficients is None:
            return pixels

        if len(calibration_coefficients) != 3 or not np.all(np.isfinite(calibration_coefficients)):
            raise ValueError("Calibration requires three finite values: A, E, T0.")
        A, E, T0 = calibration_coefficients
        with np.errstate(divide="ignore", invalid="ignore"):
            energy_squared = E ** 2 - A / (pixels + T0)
        # Match the masked calibration workflow used by the Soliton MATLAB
        # example: invalid/non-positive channels are set to zero, then removed
        # from plotted and user-selectable data after processing.
        valid = np.isfinite(energy_squared) & (energy_squared > 0)
        if not np.any(valid):
            raise ValueError(
                "The Soliton calibration coefficients do not produce any positive energies."
            )
        energy_axis = np.zeros_like(energy_squared, dtype=float)
        energy_axis[valid] = np.sqrt(energy_squared[valid])
        return energy_axis

    def _get_soliton_import_options(self, data_file):
        """Collect the acquisition settings required by SolitonTAExperimentSelfContained."""
        previous = getattr(self, "soliton_import_options", {})
        n_scans = simpledialog.askinteger(
            "Soliton Import",
            "Number of scans to combine:",
            parent=self,
            initialvalue=previous.get("n_scans", 1),
            minvalue=1,
        )
        if n_scans is None:
            return None

        if n_scans > 1 and "scan1" not in Path(data_file).name:
            messagebox.showerror(
                "Soliton Import",
                "For multiple scans, select the scan1 file. The Soliton class derives the remaining scan names from it."
            )
            return None

        is_mirrored = messagebox.askyesno(
            "Soliton Import",
            "Is this a mirrored delay scan?\n\nChoose Yes for a scan containing forward and reverse delay sweeps.",
            parent=self,
        )
        background_upper_bound = simpledialog.askfloat(
            "Soliton Background",
            "Background upper time bound (ps):\nChoose a pre-signal delay, often about -1.5 ps.",
            parent=self,
            initialvalue=previous.get("background_upper_bound", -1.5),
        )
        if background_upper_bound is None:
            return None

        calibration_text = simpledialog.askstring(
            "Soliton Energy Calibration",
            "Optional energy-calibration coefficients A, E, T0 (comma or space separated).\n"
            "Leave blank to use pixel/channel number on the horizontal axis.",
            parent=self,
            initialvalue=previous.get("calibration_text", ""),
        )
        if calibration_text is None:
            return None

        calibration_text = calibration_text.strip()
        calibration = None
        if calibration_text:
            try:
                values = [float(value) for value in calibration_text.replace(",", " ").split()]
                if len(values) != 3:
                    raise ValueError
                calibration = tuple(values)
            except ValueError:
                messagebox.showerror(
                    "Soliton Energy Calibration",
                    "Enter exactly three numeric values: A, E, T0."
                )
                return None

        chirp_text = simpledialog.askstring(
            "Soliton Chirp Correction",
            "Enter five chirp coefficients a4, a3, a2, a1, a0 (comma or space separated).\n"
            "Leave all values as zero for no chirp shift.",
            parent=self,
            initialvalue=previous.get("chirp_text", "0, 0, 0, 0, 0"),
        )
        if chirp_text is None:
            return None

        try:
            chirp_coefficients = [
                float(value) for value in chirp_text.replace(",", " ").split()
            ]
            if len(chirp_coefficients) != 5 or not np.all(np.isfinite(chirp_coefficients)):
                raise ValueError
        except ValueError:
            messagebox.showerror(
                "Soliton Chirp Correction",
                "Enter exactly five finite values: a4, a3, a2, a1, a0."
            )
            return None

        options = {
            "n_scans": n_scans,
            "is_mirrored": is_mirrored,
            "background_upper_bound": background_upper_bound,
            "calibration": calibration,
            "calibration_text": calibration_text,
            "chirp_coefficients": chirp_coefficients,
            "chirp_text": chirp_text,
        }
        self.soliton_import_options = options
        return options
    

    def _run_new_txt_pipeline(self, data_file):
        options = self._get_soliton_import_options(data_file)
        if options is None:
            raise ValueError("Soliton import was cancelled.")

        p = Path(data_file)

        folder_path = p.parent
        file_name = p.name

        dat = SolitonTAExperimentSelfContained(
            folder_path, file_name, options["n_scans"]
        )

        energy_axis_np = self._infer_energy_axis_from_txt(
            data_file, options["calibration"]
        )

        is_mirrored = options["is_mirrored"]
        upper_bound = options["background_upper_bound"]
        dat.mainSoliton_SC(
            energy_axis_np,
            is_mirrored,
            upper_bound,
            options["chirp_coefficients"],
        )

        self.pipeline_type = "soliton"
        self.raw_dat = self.proc_dat = dat
        self.soliton_has_energy_calibration = options["calibration"] is not None

        self._reset_spectral_mode_on_pull = True
        self._pull_current_dat_arrays()
        self.update_2d_map()

    def _pull_current_dat_arrays(self):
        """
        Pull TA mean, time axis, and x-axis from the current Python dat object.
        Handles both original and Soliton pipelines.
        """
        if self.proc_dat is None:
            raise ValueError("No experiment object is loaded.")

        if self.pipeline_type == "soliton":
            arr = np.asarray(self.proc_dat.TAMeanSortedBackgroundSub_CC, dtype=float)
            times = np.asarray(self.proc_dat.timesSorted_CC, dtype=float).flatten()
            xaxis = np.asarray(self.proc_dat.energyAxis_CC, dtype=float).flatten()

            if getattr(self, "soliton_has_energy_calibration", False):
                spectral_mask = np.isfinite(xaxis) & (xaxis > 0)
                native_kind = "energy"
                default_mode = "Energy (eV)"
            else:
                spectral_mask = np.isfinite(xaxis) & (xaxis >= 1)
                native_kind = "pixel"
                default_mode = "Pixel"

            if not np.any(spectral_mask):
                raise ValueError("No valid non-negative Soliton spectral channels remain after masking.")
            arr = arr[:, spectral_mask]
            native_axis = xaxis[spectral_mask]
            pixel_axis = np.arange(1, xaxis.size + 1, dtype=float)[spectral_mask]

        else:
            arr = np.asarray(self.proc_dat.TAMean, dtype=float)
            times = np.asarray(self.proc_dat.times, dtype=float).flatten()
            xaxis = np.asarray(self.proc_dat.wavelengths, dtype=float).flatten()
            spectral_mask = np.isfinite(xaxis) & (xaxis > 0)
            arr = arr[:, spectral_mask]
            native_axis = xaxis[spectral_mask]
            pixel_axis = np.arange(1, xaxis.size + 1, dtype=float)[spectral_mask]
            native_kind = "wavelength"
            default_mode = "Wavelength (nm)"

        self.proc_data = arr.copy()
        self.data = self.proc_data
        self.times = times
        self.native_spectral_axis = native_axis
        self.native_spectral_kind = native_kind
        self.pixel_axis = pixel_axis

        reset_mode = getattr(self, "_reset_spectral_mode_on_pull", False)
        if reset_mode:
            self._updating_graph_axis_controls = True
            self.spectral_axis_mode_var.set(default_mode)
            self._updating_graph_axis_controls = False
            self._last_spectral_axis_mode = default_mode
            self._reset_spectral_mode_on_pull = False
        self._set_display_spectral_axis(self.spectral_axis_mode_var.get())
        self._update_spectral_control_labels()
        if reset_mode:
            self._set_default_spectral_inputs()

        # A correction changes the signal, not the user's display settings.
        # Initialize limits only when importing a new experiment.
        if reset_mode:
            self.map_vmin_var.set(f"{np.nanmin(arr):.4g}")
            self.map_vmax_var.set(f"{np.nanmax(arr):.4g}")

        if hasattr(self, "right_dynamic_frame"):
            self._update_right_panel_for_active_tab()


    def _parse_slice_values(self, text: str, label: str):
        """Parse a comma-separated string into a sorted list of floats.
        Returns None and shows an error dialog on bad input."""
        try:
            vals = [float(v.strip()) for v in text.split(",") if v.strip()]
            if not vals or not np.all(np.isfinite(vals)):
                raise ValueError("empty")
            return sorted(vals)
        except ValueError:
            messagebox.showerror(
                "Input Error",
                f"Invalid {label} — enter comma-separated numbers.\n"
                f'Example: "0.1, 1, 10, 100"'
            )
            return None
        
    def _autoscale_time_trace_yaxis(self, wl_range):
        """Autoscale from TA data and visible overlays inside the wavelength window."""
        if self.data is None or self.wavelength is None:
            return

        wl_min, wl_max = wl_range
        mask = (self.wavelength >= wl_min) & (self.wavelength <= wl_max)
        if not np.any(mask):
            return

        visible_values = [self.data[:, mask].ravel()]

        # Loaded spectra should be scaled independently by their selected scale
        # factor, but still participate in the visible graph range when toggled on.
        for overlay_key, overlay in getattr(self, "time_trace_overlays", {}).items():
            if not self._get_overlay_visible_var(overlay_key).get():
                continue
            df = overlay.get("data")
            scale = overlay.get("scale")
            if df is None or scale is None:
                continue
            overlay_wavelengths = self._wavelengths_to_current_spectral_axis(
                df["Wavelength (nm)"].to_numpy(dtype=float)
            )
            overlay_values = float(scale) * df["Absorbance (AU)"].to_numpy(dtype=float)
            overlay_mask = (
                np.isfinite(overlay_wavelengths)
                & np.isfinite(overlay_values)
                & (overlay_wavelengths >= wl_min)
                & (overlay_wavelengths <= wl_max)
            )
            if np.any(overlay_mask):
                visible_values.append(overlay_values[overlay_mask])

        visible_data = np.concatenate(visible_values)
        visible_data = visible_data[np.isfinite(visible_data)]
        if visible_data.size == 0:
            return

        ymin = np.nanmin(visible_data)
        ymax = np.nanmax(visible_data)

        if np.isfinite(ymin) and np.isfinite(ymax):
            if ymin == ymax:
                pad = abs(ymin) * 0.05 if ymin != 0 else 1e-6
            else:
                pad = 0.05 * (ymax - ymin)
            self.ax_time.set_ylim(ymin - pad, ymax + pad)

    def _get_overlay_visible_var(self, overlay_key):
        """Return the Tk BooleanVar associated with a time-trace overlay."""
        if overlay_key == "ground_state":
            return self.ground_state_visible_var
        if overlay_key == "fluorescence":
            return self.fluorescence_visible_var
        raise ValueError(f"Unknown overlay type: {overlay_key}")

    def _get_overlay_toggle(self, overlay_key):
        """Return the Checkbutton widget associated with a time-trace overlay."""
        if overlay_key == "ground_state":
            return self.ground_state_toggle
        if overlay_key == "fluorescence":
            return self.fluorescence_toggle
        raise ValueError(f"Unknown overlay type: {overlay_key}")


    def _remove_time_trace_overlay_artist(self, overlay_key):
        """Remove one overlay line from the time-domain axis and clear its handle."""
        overlay = self.time_trace_overlays.get(overlay_key)
        if overlay is None:
            return

        old_line = overlay.get("line")
        if old_line is not None:
            try:
                old_line.remove()
            # A prior axis clear detaches the artist, and Matplotlib then raises
            # NotImplementedError instead of removing it a second time.
            except (ValueError, NotImplementedError, AttributeError):
                pass
            overlay["line"] = None

    def _validate_time_domain_data(self):
        """Return True when the time-domain plot has consistent arrays to graph."""
        if getattr(self, "data", None) is None or getattr(self, "wavelength", None) is None or getattr(self, "times", None) is None:
            messagebox.showwarning("No Data", "Load a data file first.")
            return False

        if self.data.ndim != 2:
            messagebox.showerror("Data Error", "Time-domain plotting expects a 2D data array.")
            return False

        if len(self.times) != self.data.shape[0]:
            messagebox.showerror(
                "Data Error",
                "The number of time points does not match the number of data rows."
            )
            return False

        if len(self.wavelength) != self.data.shape[1]:
            messagebox.showerror(
                "Data Error",
                "The number of spectral-axis points does not match the number of data columns."
            )
            return False

        if not np.any(np.isfinite(self.times)) or not np.any(np.isfinite(self.wavelength)):
            messagebox.showerror("Data Error", "Time or spectral axes contain no finite values.")
            return False

        return True

    def _current_time_domain_wavelength_range(self):
        """Parse the tab-local spectral range field, if the user entered one."""
        if getattr(self, "time_trace_wl_range_var", None) is None:
            return None

        range_text = self.time_trace_wl_range_var.get().strip()
        if not range_text:
            return None

        spectral_quantity, _, _ = self._spectral_axis_metadata()
        return self._parse_range_values(range_text, spectral_quantity.lower())

    def _time_domain_wavelength_mask(self, wl_range):
        """Return a valid mask for the selected time-domain spectral range."""
        finite_mask = np.isfinite(self.wavelength)

        if wl_range is None:
            mask = finite_mask
        else:
            wl_min, wl_max = wl_range
            mask = finite_mask & (self.wavelength >= wl_min) & (self.wavelength <= wl_max)

        if not np.any(mask):
            spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
            if wl_range is None:
                messagebox.showerror(
                    "Range Error", f"No finite {spectral_quantity.lower()} values are available to plot."
                )
            else:
                messagebox.showerror(
                    "Range Error",
                    f"No {spectral_quantity.lower()} channels found in "
                    f"{wl_range[0]:g}-{wl_range[1]:g} {spectral_units}."
                )
            return None

        return mask

    def _load_absorbance_csv(self, file_path):
        """
        Load a spectrum CSV with required columns:
            Wavelength (nm), Absorbance (AU)
        and optional column:
            Std.Dev.
        Returns a clean DataFrame sorted by wavelength.
        """
        # 1. Handle encodings safely
        df = None
        for encoding in ["utf-8", "utf-16", "utf-8-sig", "latin1"]:
            try:
                df = pd.read_csv(file_path, encoding=encoding) 
                break
            except UnicodeDecodeError:
                continue
        if df is None:
            messagebox.showerror("CSV Error", "Could not decode the CSV file.")
            return None

        # Clean whitespace from column headers
        df.columns = [str(c).strip() for c in df.columns]

        # 2. Extract Data Series based on headers or positions
        if "Wavelength (nm)" in df.columns and "Absorbance (AU)" in df.columns:
            wavelength_raw = df["Wavelength (nm)"]
            absorbance_raw = df["Absorbance (AU)"]
            std_dev_raw = df.get("Std.Dev.", None)  # Safe fetch if it exists
        else:
            # Fallback to positional parsing if headers don't match
            if df.shape[1] < 2:
                messagebox.showerror(
                    "CSV Error",
                    "CSV must contain at least two columns: wavelength and absorbance."
                )
                return None
            wavelength_raw = df.iloc[:, 0]
            absorbance_raw = df.iloc[:, 1]
            # Assume 3rd column is Std.Dev if it exists
            std_dev_raw = df.iloc[:, 2] if df.shape[1] >= 3 else None

        # 3. Force values to numeric data types (coerce strings/errors to NaN)
        wavelength_numeric = pd.to_numeric(wavelength_raw, errors="coerce")
        absorbance_numeric = pd.to_numeric(absorbance_raw, errors="coerce")

        # 4. Filter for rows where BOTH main metrics are valid numbers
        valid_mask = wavelength_numeric.notna() & absorbance_numeric.notna()
        
        if not valid_mask.any():
            messagebox.showerror(
                "CSV Error",
                "No valid numeric wavelength/absorbance rows found."
            )
            return None

        # 5. Build a fresh, standardized DataFrame using the valid rows
        clean_data = {
            "Wavelength (nm)": wavelength_numeric[valid_mask],
            "Absorbance (AU)": absorbance_numeric[valid_mask]
        }

        # Handle standard deviation if present
        if std_dev_raw is not None:
            std_dev_numeric = pd.to_numeric(std_dev_raw, errors="coerce")
            clean_data["Std.Dev."] = std_dev_numeric[valid_mask]

        clean_df = pd.DataFrame(clean_data)

        # 6. Safely sort by Wavelength
        return clean_df.sort_values(by="Wavelength (nm)").reset_index(drop=True)

    def _get_time_trace_wavelength_mask(self, overlay_wavelengths):
        """Apply the current time-domain wavelength range to an overlay spectrum."""
        range_text = getattr(self, "time_trace_wl_range_var", tk.StringVar(value="")).get().strip()
        if not range_text:
            return np.ones_like(overlay_wavelengths, dtype=bool), None

        wl_range = self._parse_range_values(range_text, "wavelength")
        if wl_range is None:
            return None, None

        wl_min, wl_max = wl_range
        mask = (overlay_wavelengths >= wl_min) & (overlay_wavelengths <= wl_max)
        return mask, wl_range

    def plot_scaled_absorbance_overlay(self, overlay_key):
        """
        Select a CSV, ask for a scale factor, then overlay
        scale factor * Absorbance (AU) on the Time-Domain Traces plot.
        """
        if overlay_key not in getattr(self, "time_trace_overlays", {}):
            messagebox.showerror("Overlay Error", f"Unknown overlay type: {overlay_key}")
            return

        overlay = self.time_trace_overlays[overlay_key]
        label = overlay["label"]

        file_path = filedialog.askopenfilename(
            parent=self,
            title=f"Select {label} CSV",
            filetypes=[("CSV Files", "*.csv"), ("All Files", "*")]
        )
        if not file_path:
            return

        scale = simpledialog.askfloat(
            f"{label} Scaling Factor",
            f"Enter scaling factor for {label}:\n\nPlotted value = scaling factor * Absorbance (AU)",
            parent=self,
            initialvalue=1.0
        )
        if scale is None:
            return

        try:
            df = self._load_absorbance_csv(file_path)
        except Exception as e:
            messagebox.showerror("CSV Error", str(e))
            self.status_label.config(text=f"Status: Could not load {label} CSV.")
            return

        # Do not enable toggles or overwrite a good overlay with a failed import.
        if df is None or df.empty:
            self.status_label.config(text=f"Status: Could not load {label} CSV.")
            return

        overlay.update({
            "data": df,
            "scale": float(scale),
            "file_path": file_path,
        })

        # Set visibility before plotting so re-importing an overlay after it was hidden
        # does not create a hidden line while the checkbox says it is shown.
        self._get_overlay_visible_var(overlay_key).set(True)
        self._get_overlay_toggle(overlay_key).config(state="normal")

        plotted = self._plot_or_refresh_time_trace_overlay(overlay_key, redraw=False, warn_if_empty=True)
        if (
            plotted
            and getattr(self, "data", None) is not None
            and getattr(self, "wavelength", None) is not None
            and getattr(self, "time_trace_manual_signal_range", None) is None
        ):
            self._autoscale_time_trace_yaxis(self._time_trace_visible_wavelength_range())
        self._refresh_time_trace_legend()
        self.fig_time.tight_layout()
        self.canvas_time.draw()

        if plotted:
            self.status_label.config(
                text=f"Status: {label} plotted with scale factor {float(scale):g}."
            )
        else:
            self.status_label.config(
                text=f"Status: {label} loaded, but no points are inside the current spectral range."
            )

    def _plot_or_refresh_time_trace_overlay(self, overlay_key, redraw=True, warn_if_empty=False):
        """Draw or redraw one stored absorbance overlay on the time-domain axis."""
        overlay = self.time_trace_overlays.get(overlay_key)
        if overlay is None:
            return False

        df = overlay.get("data")
        scale = overlay.get("scale")
        if df is None or scale is None:
            return False

        self._remove_time_trace_overlay_artist(overlay_key)

        required_cols = {"Wavelength (nm)", "Absorbance (AU)"}
        if not required_cols.issubset(set(df.columns)):
            messagebox.showerror(
                "CSV Error",
                f"{overlay['label']} data is missing required columns: Wavelength (nm), Absorbance (AU)."
            )
            return False

        wavelengths = self._wavelengths_to_current_spectral_axis(
            df["Wavelength (nm)"].to_numpy(dtype=float)
        )
        scaled_absorbance = float(scale) * df["Absorbance (AU)"].to_numpy(dtype=float)
        valid = np.isfinite(wavelengths) & np.isfinite(scaled_absorbance)
        wavelengths = wavelengths[valid]
        scaled_absorbance = scaled_absorbance[valid]

        if wavelengths.size == 0:
            if warn_if_empty:
                messagebox.showwarning(
                    "CSV Warning",
                    f"{overlay['label']} has no valid numeric wavelength/absorbance points."
                )
            return False

        mask, wl_range = self._get_time_trace_wavelength_mask(wavelengths)
        if mask is None:
            return False
        if not np.any(mask):
            if warn_if_empty:
                messagebox.showwarning(
                    "Range Warning",
                    f"{overlay['label']} has no wavelengths inside the selected visible range."
                )
            return False

        (line,) = self.ax_time.plot(
            wavelengths[mask],
            scaled_absorbance[mask],
            lw=2.0,
            ls="--",
            label=f"{overlay['label']} x {float(scale):g}"
        )
        overlay["line"] = line

        visible = self._get_overlay_visible_var(overlay_key).get()
        line.set_visible(visible)

        if redraw:
            self._refresh_time_trace_legend()
            self.fig_time.tight_layout()
            self.canvas_time.draw()

        return True

    def _refresh_time_trace_overlays(self):
        """Redraw every loaded overlay after the time-domain axis is cleared or replotted."""
        for overlay_key in self.time_trace_overlays:
            self._plot_or_refresh_time_trace_overlay(overlay_key, redraw=False, warn_if_empty=False)

    def toggle_time_trace_overlay(self, overlay_key):
        """Show/hide a plotted absorbance overlay without deleting it."""
        overlay = self.time_trace_overlays.get(overlay_key)
        if overlay is None:
            return

        line = overlay.get("line")

        # After Clear, Plot, or axis re-creation, the stored data can exist while the
        # Matplotlib line handle is gone. Recreate it so the checkbox always works.
        if line is None and overlay.get("data") is not None and overlay.get("scale") is not None:
            self._plot_or_refresh_time_trace_overlay(overlay_key, redraw=False, warn_if_empty=False)
            line = overlay.get("line")

        if line is None:
            return

        line.set_visible(self._get_overlay_visible_var(overlay_key).get())
        if (
            getattr(self, "data", None) is not None
            and getattr(self, "wavelength", None) is not None
            and getattr(self, "time_trace_manual_signal_range", None) is None
        ):
            self._autoscale_time_trace_yaxis(self._time_trace_visible_wavelength_range())
        self._refresh_time_trace_legend()
        self.fig_time.tight_layout()
        self.canvas_time.draw()

    def _refresh_time_trace_legend(self):
        """Show only visible time traces and overlays in the legend."""
        handles, labels = self.ax_time.get_legend_handles_labels()
        visible_pairs = [
            (handle, label)
            for handle, label in zip(handles, labels)
            if getattr(handle, "get_visible", lambda: True)()
        ]

        legend = self.ax_time.get_legend()
        if legend is not None:
            legend.remove()

        if visible_pairs:
            visible_handles, visible_labels = zip(*visible_pairs)
            self.ax_time.legend(visible_handles, visible_labels, fontsize=8, framealpha=0.7)

    def _time_trace_visible_wavelength_range(self):
        """Return the current time-trace wavelength window, or the full data range."""
        wl_range = self._current_time_domain_wavelength_range()
        if wl_range is not None:
            return wl_range
        return float(np.nanmin(self.wavelength)), float(np.nanmax(self.wavelength))

    def plot_time_slices(self):
        """Plot spectral slices at the requested time values (Tab 1)."""
        if not self._validate_time_domain_data():
            return

        # Pressing Plot or applying a wavelength window returns to automatic
        # signal scaling. Re-graph applies an explicit Signal range afterwards.
        self.time_trace_manual_signal_range = None

        targets = self._parse_slice_values(self.time_slice_var.get(), "time")
        if targets is None:
            return

        wl_range = self._current_time_domain_wavelength_range()
        if wl_range is None and getattr(self, "time_trace_wl_range_var", None) is not None:
            # _current_time_domain_wavelength_range already displays the parse error.
            range_text = self.time_trace_wl_range_var.get().strip()
            if range_text:
                return

        plot_mask = self._time_domain_wavelength_mask(wl_range)
        if plot_mask is None:
            return

        self.ax_time.cla()
        self.ax_time.set_title("Time-Domain Traces")
        spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
        self.ax_time.set_xlabel(f"{spectral_quantity} ({spectral_units})")
        self.ax_time.set_ylabel("ΔA")
        self.ax_time.grid(True)
        self.ax_time.axhline(0, color='gray', lw=0.8, ls='--')

        cmap = colormaps["plasma"]
        colors = [cmap(i / max(len(targets) - 1, 1)) for i in range(len(targets))]

        for t_req, color in zip(targets, colors):
            idx = int(np.nanargmin(np.abs(self.times - t_req)))
            t_actual = self.times[idx]
            self.ax_time.plot(
                self.wavelength[plot_mask],
                self.data[idx, :][plot_mask],
                color=color,
                lw=1.5,
                label=f"{t_actual:.3g} ps"
            )

        if wl_range is not None:
            self.ax_time.set_xlim(*wl_range)
            self._autoscale_time_trace_yaxis(wl_range)
        else:
            full_range = (float(np.nanmin(self.wavelength)), float(np.nanmax(self.wavelength)))
            self.ax_time.set_xlim(*full_range)
            self._autoscale_time_trace_yaxis(full_range)

        self._apply_selected_scale(
            self.ax_time, "x", self.spectral_scale_var.get(), self.wavelength
        )

        self._refresh_time_trace_overlays()
        self._refresh_time_trace_legend()
        self.fig_time.tight_layout()
        self.canvas_time.draw()
        self._update_fitting_ta_chart(self.ax_time)
        self.status_label.config(text="Status: Time-domain traces plotted.")

    def plot_wavelength_slices(self):
        """Plot ΔA vs time for each requested spectral coordinate.

        If an averaging range is provided, each kinetic trace is averaged over
        wl_req +/- range_nm.
        Example:
            wavelengths = 500, 550, 600
            range = 10
            averages over 490-510, 540-560, 590-610 nm
        """
        if not hasattr(self, 'data') or self.data is None:
            messagebox.showwarning("No Data", "Load a data file first.")
            return

        spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
        targets = self._parse_slice_values(
            self.wl_slice_var.get(), spectral_quantity.lower()
        )
        if targets is None:
            return

        try:
            avg_range = float(self.wl_avg_range_var.get().strip())
            if not np.isfinite(avg_range) or avg_range < 0:
                raise ValueError
        except ValueError:
            messagebox.showerror(
                "Input Error",
                f"Invalid {spectral_quantity.lower()} averaging range — enter a non-negative number."
            )
            return

        self.ax_wl.cla()
        self.ax_wl.set_title("Wavelength-Domain Traces")
        self.ax_wl.set_xlabel("Time (ps)")
        self.ax_wl.set_ylabel("ΔA")
        self.ax_wl.grid(True)
        self.ax_wl.axhline(0, color='gray', lw=0.8, ls='--')

        cmap = colormaps["viridis"]
        colors = [cmap(i / max(len(targets) - 1, 1)) for i in range(len(targets))]

        for wl_req, color in zip(targets, colors):
            if avg_range == 0:
                # Original behavior: use nearest spectral channel.
                idx = int(np.argmin(np.abs(self.wavelength - wl_req)))
                wl_actual = self.wavelength[idx]
                trace = self.data[:, idx]
                label = f"{wl_actual:.4g} {spectral_units}"

            else:
                wl_min = wl_req - avg_range
                wl_max = wl_req + avg_range
                mask = (self.wavelength >= wl_min) & (self.wavelength <= wl_max)

                if not np.any(mask):
                    messagebox.showwarning(
                        "Range Warning",
                        f"No {spectral_quantity.lower()} channels found in "
                        f"{wl_min:g}-{wl_max:g} {spectral_units}."
                    )
                    continue

                # Average ΔA over the selected wavelength columns at each time point
                trace = np.nanmean(self.data[:, mask], axis=1)

                actual_min = np.nanmin(self.wavelength[mask])
                actual_max = np.nanmax(self.wavelength[mask])
                label = (
                    f"{wl_req:.4g} {spectral_units} avg "
                    f"({actual_min:.4g}-{actual_max:.4g})"
                )

            self.ax_wl.plot(
                self.times,
                trace,
                color=color,
                lw=1.5,
                label=label
            )

        self._apply_selected_scale(
            self.ax_wl, "x", self.time_scale_var.get(), self.times
        )

        self.ax_wl.legend(fontsize=8, framealpha=0.7)
        self.fig_wl.tight_layout()
        self.canvas_wl.draw()
        self._update_fitting_ta_chart(self.ax_wl)

        if avg_range == 0:
            self.status_label.config(text="Status: Wavelength-domain traces plotted.")
        else:
            self.status_label.config(
                text=(
                    f"Status: Spectral traces averaged over +/- {avg_range:g} "
                    f"{spectral_units}."
                )
            )

    def _parse_range_values(self, text: str, label: str):
        """Parse a comma-separated pair of floats into (low, high)."""
        try:
            vals = [float(v.strip()) for v in text.split(",") if v.strip()]
            if len(vals) != 2 or not np.all(np.isfinite(vals)) or vals[0] == vals[1]:
                raise ValueError("Expected exactly two numbers.")
            low, high = vals
            if low > high:
                low, high = high, low
            return low, high
        except ValueError:
            messagebox.showerror(
                "Input Error",
                f"Invalid {label} range — enter two comma-separated numbers.\n"
                f'Example: "450, 700"'
            )
            return None


    def apply_time_trace_wavelength_range(self):
        """Limit the visible spectral range in the time-domain traces plot only."""
        if not self._validate_time_domain_data():
            return

        spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
        parsed = self._parse_range_values(
            self.time_trace_wl_range_var.get(), spectral_quantity.lower()
        )
        if parsed is None:
            return

        wl_min, wl_max = parsed
        mask = self._time_domain_wavelength_mask((wl_min, wl_max))
        if mask is None:
            return

        # Replot instead of only changing axis limits, so time traces, overlays, and
        # legends are all regenerated from the same range state.
        self.plot_time_slices()
        self.status_label.config(
            text=(
                f"Status: Time-trace {spectral_quantity.lower()} view set to "
                f"{wl_min:g} - {wl_max:g} {spectral_units}."
            )
        )

    def reset_time_trace_wavelength_range(self):
        """Reset the time-domain traces x-axis to the full spectral span."""
        if self.wavelength is None:
            return
        self.time_trace_wl_range_var.set(f"{np.nanmin(self.wavelength):.4g}, {np.nanmax(self.wavelength):.4g}")

        if self._validate_time_domain_data():
            self.plot_time_slices()
        else:
            self.ax_time.set_xlim(np.nanmin(self.wavelength), np.nanmax(self.wavelength))
            self.fig_time.tight_layout()
            self.canvas_time.draw()

        self.status_label.config(text="Status: Time-trace spectral view reset.")

    def _clear_slice_axis(self, ax, canvas, xlabel, ylabel, title):
        """Reset a slice plot to its blank placeholder state."""
        ax.cla()
        ax.set_title(title)
        if ax is getattr(self, "ax_time", None):
            spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
            xlabel = f"{spectral_quantity} ({spectral_units})"
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.grid(True)
        ax.text(
            0.5, 0.5, "Load data, then enter values above",
            ha='center', va='center', transform=ax.transAxes,
            fontsize=12, color='gray', alpha=0.5
        )

        if ax is getattr(self, "ax_time", None):
            for overlay in getattr(self, "time_trace_overlays", {}).values():
                overlay["line"] = None

        canvas.draw()


    def reset_map_clamp(self):
        """Reset min/max fields to the actual data range and redraw."""
        if self.data is not None:
            self.map_vmin_var.set(f"{self.data.min():.4g}")
            self.map_vmax_var.set(f"{self.data.max():.4g}")
            self.update_2d_map()

    @staticmethod
    def _ta_map_color_norm(vmin, vmax):
        """Keep the original zero-centered color mapping in every TA map."""
        norm_vmin = vmin if vmin < 0 else -max(abs(vmax), 1e-12)
        norm_vmax = vmax if vmax > 0 else max(abs(vmin), 1e-12)
        return TwoSlopeNorm(vmin=norm_vmin, vcenter=0.0, vmax=norm_vmax)

    def update_2d_map(self):
        if self.data is None or self.times is None or self.wavelength is None:
            return

        time_values = np.asarray(self.times, dtype=float)
        spectral_values = np.asarray(self.wavelength, dtype=float)
        time_mask = np.isfinite(time_values)
        spectral_mask = np.isfinite(spectral_values)
        if self._matplotlib_scale(self.time_scale_var.get()) == "log":
            time_mask &= time_values > 0
        if self._matplotlib_scale(self.spectral_scale_var.get()) == "log":
            spectral_mask &= spectral_values > 0
        if np.count_nonzero(time_mask) < 2 or np.count_nonzero(spectral_mask) < 2:
            messagebox.showwarning(
                "Invalid Graph Scale",
                "The selected log scale requires at least two positive finite axis values."
            )
            return

        plotted_times = time_values[time_mask]
        plotted_spectral = spectral_values[spectral_mask]
        plotted_data = self.data[np.ix_(time_mask, spectral_mask)]
        time_order = np.argsort(plotted_times)
        spectral_order = np.argsort(plotted_spectral)
        plotted_times = plotted_times[time_order]
        plotted_spectral = plotted_spectral[spectral_order]
        plotted_data = plotted_data[np.ix_(time_order, spectral_order)]

        # Parse vmin/vmax from entry fields; fall back to data range if invalid
        try:
            vmin = float(self.map_vmin_var.get())
        except (ValueError, AttributeError):
            vmin = self.data.min() if self.data is not None else None

        try:
            vmax = float(self.map_vmax_var.get())
        except (ValueError, AttributeError):
            vmax = self.data.max() if self.data is not None else None

        if not np.isfinite(vmin) or not np.isfinite(vmax):
            messagebox.showerror("Map Color Range", "Map color limits must be finite numbers.")
            return
        if vmin > vmax:
            vmin, vmax = vmax, vmin
        if vmin == vmax:
            color_padding = abs(vmin) * 0.05 if vmin != 0 else 1e-12
            vmin -= color_padding
            vmax += color_padding

        # Keep zero at the neutral midpoint of Matplotlib's RdBu_r map, even
        # when the user selects a one-sided clamp range.
        color_norm = self._ta_map_color_norm(vmin, vmax)

        # Keep the previous map intact if validation rejects the new settings.
        self.canvas_tab2.interaction.clear_hover()
        self.map_fig.clear()
        self.map_ax = self.map_fig.add_subplot(111)
        self.map_fig.subplots_adjust(left=.12, right=.95, bottom=.12, top=.93)

        # Clamp the data so values outside [vmin, vmax] are pinned to the boundary
        display_data = np.clip(plotted_data, vmin, vmax)
        
        # pcolormesh preserves calibrated/nonlinear axes and descending
        # wavelength axes, unlike an image extent.
        im = self.map_ax.pcolormesh(
            plotted_spectral,
            plotted_times,
            display_data,
            shading="auto",
            cmap="RdBu_r",
            norm=color_norm,
        )
        self.map_ax._lab_heatmap_data = (plotted_spectral, plotted_times, plotted_data)

        spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
        self.map_ax.set_title("2D Map View")
        self.map_ax.set_xlabel(f"{spectral_quantity} ({spectral_units})")
        self.map_ax.set_ylabel("Time (ps)")
        self._apply_selected_scale(
            self.map_ax, "x", self.spectral_scale_var.get(), plotted_spectral
        )
        self._apply_selected_scale(
            self.map_ax, "y", self.time_scale_var.get(), plotted_times
        )

        # Add colorbar if toggled
        if self.colorbar_toggle_var.get():
            self.map_colorbar = self.map_fig.colorbar(im, ax=self.map_ax)
        else:
            self.map_colorbar = None

        row, column = self._map_selection or (int(np.argmin(abs(self.times - 1))),
                                             int(np.nanargmin(abs(self.wavelength - np.nanmedian(self.wavelength)))))
        if row >= self.times.size or not time_mask[row]:
            valid = np.flatnonzero(time_mask)
            row = int(valid[np.argmin(abs(self.times[valid] - 1))])
        if column >= self.wavelength.size or not spectral_mask[column]:
            column = int(np.flatnonzero(spectral_mask)[0])
        self._map_selection = (row, column)
        self._map_vertical = self.map_ax.axvline(self.wavelength[column], color=".25", lw=.8, ls="--", gid="lab-selection")
        self._map_horizontal = self.map_ax.axhline(self.times[row], color=".25", lw=.8, ls="--", gid="lab-selection")
        # Redraw the canvas
        self.canvas_tab2.draw()

    def _on_ta_map_click(self, event):
        if event.inaxes is not self.map_ax or event.xdata is None or event.ydata is None or self.data is None:
            return
        row = int(np.nanargmin(abs(self.times - event.ydata)))
        column = int(np.nanargmin(abs(self.wavelength - event.xdata)))
        self._map_selection = (row, column)
        self._map_vertical.set_xdata([self.wavelength[column]] * 2)
        self._map_horizontal.set_ydata([self.times[row]] * 2)
        self.canvas_tab2.draw_idle()
        _, units, _ = self._spectral_axis_metadata()
        self._update_status(f"Selected {self.wavelength[column]:.6g} {units}, {self.times[row]:.6g} ps; ΔA={self.data[row, column]:.6g}. Plot selected slices to use the trace tabs.")

    def _plot_selected_map_slices(self):
        if self.data is None or self._map_selection is None:
            messagebox.showwarning("No TA Selection", "Load TA data and click a point on the map.", parent=self)
            return
        row, column = self._map_selection
        self.time_slice_var.set(f"{self.times[row]:.12g}")
        self.wl_slice_var.set(f"{self.wavelength[column]:.12g}")
        self.plot_time_slices()
        self.plot_wavelength_slices()
        self._update_status("Selected TA spectrum and kinetic trace plotted in the trace tabs and Fitting.")
            
    def background_correction(self):
        """
        Apply background correction to the current working copy.
        """
        if self.raw_dat is None:
            messagebox.showwarning("No Data", "Load data before running background correction.")
            return

        upper_val = simpledialog.askfloat(
            "Background Correction",
            "Background upper time bound (ps):\n"
            "Use a pre-signal delay. The nearest measured delay is included in the average.",
            parent=self
        )
        if upper_val is None:
            return

        self.status_label.config(
            text=f"Status: Running background correction (upper={upper_val})..."
        )
        logging.getLogger("LabInterface").info(
            "Background correction: pipeline=%s cutoff=%s", self.pipeline_type, upper_val)
        self.update_idletasks()

        try:
            dat = self._get_working_dat()
            delay_axis = dat.timesSorted if self.pipeline_type == "soliton" else dat.times
            if not np.isfinite(upper_val) or not np.min(delay_axis) <= upper_val <= np.max(delay_axis):
                raise ValueError("Background cutoff must be finite and inside the measured delay range.")
            if self.pipeline_type == "soliton":
                dat.backgroundSubtractSoliton_SC(float(upper_val))
                detail = (
                    f"Background correction complete: averaged {dat.backgroundSubtractionUpperBoundInxed + 1} "
                    f"delays through {dat.backgroundSubtractionUpperBound:.6g} ps."
                )
            else:
                dat.subtractTABackground(float(upper_val))
                detail = "Background correction complete."

            self._refresh_dat(detail)

        except Exception as e:
            if not isinstance(e, ValueError):
                logging.getLogger("LabInterface").exception("Background correction failed")
            messagebox.showerror("Processing Error", str(e), parent=self)
            self.status_label.config(text=f"Status: Error during background correction. {e}")

    def dispersion_correction(self):
        """Show options for dispersion correction."""
        signal_state = "normal" if self.data is not None else "disabled"

        # Small top-level chooser window
        chooser = tk.Toplevel(self)
        chooser.title("Dispersion Correction Options")
        chooser.transient(self)
        make_dialog_modal(chooser)
        chooser.geometry("480x270")

        ttk.Label(chooser, text="Choose dispersion correction action:", padding=8).pack()

        def add_solvent_button():
            ttk.Button(
                chooser, text="Solvent Reference Correction",
                command=lambda: [chooser.destroy(), self._open_solvent_reference_page()],
            ).pack(fill="x", padx=20, pady=4)

        if self.pipeline_type == "soliton":
            ttk.Label(
                chooser,
                text="Soliton data uses its five-coefficient chirp polynomial.",
                wraplength=400,
            ).pack(padx=20, pady=(0, 4))
            ttk.Button(
                chooser,
                text="Interactive Point-Selection Correction",
                state=signal_state,
                command=lambda: [chooser.destroy(), self._open_interactive_dispersion_dialog()],
            ).pack(fill="x", padx=20, pady=4)
            ttk.Button(
                chooser,
                text="Apply Soliton Chirp Correction",
                state=signal_state,
                command=lambda: [chooser.destroy(), self._open_soliton_chirp_dialog()],
            ).pack(fill="x", padx=20, pady=4)
            add_solvent_button()
            chooser.bind("<Escape>", lambda e: chooser.destroy())
            return

        ttk.Button(
            chooser,
            text="Interactive Point-Selection Correction",
            state=signal_state,
            command=lambda: [chooser.destroy(), self._open_interactive_dispersion_dialog()],
        ).pack(fill='x', padx=20, pady=4)
        ttk.Button(
            chooser,
            text="Apply External Coefficients",
            state=signal_state,
            command=lambda: [chooser.destroy(), self._open_apply_external_dialog()],
        ).pack(fill="x", padx=20, pady=4)
        add_solvent_button()

        chooser.bind("<Escape>", lambda e: chooser.destroy())

    def _open_apply_external_dialog(self):
        """Prompt for the legacy quadratic dispersion coefficients and apply them."""
        if self.pipeline_type == "soliton":
            self._open_soliton_chirp_dialog()
            return

        dat = self._get_working_dat()
        if not isinstance(dat, TAExperiment):
            return messagebox.showerror(
                "Dispersion Correction",
                "External dispersion correction requires a TAExperiment data set.",
            )

        default_coefficients = [
            -7.44208608527694e-06,
            0.00672243358275736,
            -0.951026821920219,
        ]
        loaded_coefficients = np.asarray(
            getattr(dat, "dispersionFitCoefficients", []), dtype=float
        ).reshape(-1)
        if loaded_coefficients.size == 3 and np.all(np.isfinite(loaded_coefficients)):
            default_coefficients = loaded_coefficients.tolist()

        dlg = tk.Toplevel(self)
        dlg.title("Apply External Dispersion Coefficients")
        dlg.transient(self)
        make_dialog_modal(dlg)
        dlg.resizable(False, False)
        dlg.geometry("600x220")

        ttk.Label(
            dlg,
            text=(
                "Enter a2, a1, a0 (highest power first), separated by commas or spaces.\n"
                "The delay correction is a2·pixel² + a1·pixel + a0, in ps."
            ),
            wraplength=560,
            padding=8,
        ).pack(anchor="w")

        entry_var = tk.StringVar(
            value=", ".join(f"{value:.18g}" for value in default_coefficients)
        )
        entry = ttk.Entry(dlg, textvariable=entry_var, width=72)
        entry.pack(fill="x", padx=8, pady=6)
        entry.focus_set()
        entry.selection_range(0, "end")

        status_var = tk.StringVar(value="")
        ttk.Label(dlg, textvariable=status_var, foreground="red").pack(
            anchor="w", padx=8
        )

        def apply_coefficients(event=None):
            try:
                coefficients = [
                    float(value)
                    for value in entry_var.get().replace(",", " ").split()
                ]
                if len(coefficients) != 3 or not np.all(np.isfinite(coefficients)):
                    raise ValueError("Enter exactly three finite numbers.")
                dat.applyExternalDispersionCorrection(coefficients)
            except Exception as exc:
                status_var.set(f"Correction failed: {exc}")
                self._update_status("Error during external dispersion correction.")
                return

            dlg.destroy()
            self._refresh_dat("External dispersion correction applied.")

        buttons = ttk.Frame(dlg, padding=8)
        buttons.pack(fill="x", side="bottom")
        ttk.Button(buttons, text="Cancel", command=dlg.destroy).pack(
            side="right", padx=4
        )
        ttk.Button(buttons, text="Apply", command=apply_coefficients).pack(
            side="right", padx=4
        )
        dlg.bind("<Return>", apply_coefficients)
        dlg.bind("<Escape>", lambda event: dlg.destroy())

    def _open_interactive_dispersion_dialog(self, reference=None):
        """Pick time-zero points on the TA map, fit them, and correct dispersion."""
        dat = self._get_working_dat() if reference is None else None
        is_soliton = reference is None and self.pipeline_type == "soliton"
        if reference is None and not isinstance(dat, (TAExperiment, SolitonTAExperimentSelfContained)):
            return messagebox.showerror(
                "Dispersion Correction",
                "Interactive dispersion correction requires a TA experiment.",
            )

        if reference is not None:
            valid = np.isfinite(reference.axis) & (reference.axis > 0)
            pixels = reference.pixels[valid]
            times = reference.times
            ta_data = reference.baseline[:, valid]
        elif is_soliton:
            # Fit the unshifted baseline-subtracted map. Retain original pixel
            # numbers even when invalid energy-calibration channels are hidden.
            pixels = np.arange(1, dat.energyAxis.size + 1, dtype=float)
            times = np.asarray(dat.timesSorted, dtype=float).reshape(-1)
            ta_data = np.asarray(dat.TAMeanSortedBackgroundSub, dtype=float)
            valid = np.isfinite(dat.energyAxis) & (dat.energyAxis > 0)
            pixels, ta_data = pixels[valid], ta_data[:, valid]
        else:
            pixels = np.asarray(dat.pixels, dtype=float).reshape(-1)
            times = np.asarray(dat.times, dtype=float).reshape(-1)
            ta_data = np.asarray(dat.TAMean, dtype=float)
        if ta_data.shape != (times.size, pixels.size):
            return messagebox.showerror(
                "Dispersion Correction", "The TA matrix does not match its pixel and time axes."
            )

        dlg = tk.Toplevel(self)
        dlg.title("Fit Solvent Time Zero" if reference is not None else "Interactive Dispersion Correction")
        dlg.transient(self.solvent_window if reference is not None else self)
        make_dialog_modal(dlg)
        dlg.geometry("1050x800")
        dlg.minsize(850, 650)
        dlg.grid_columnconfigure(0, weight=1)
        dlg.grid_rowconfigure(3, weight=1)

        ttk.Label(
            dlg,
            text=(
                "Left-click the time-zero feature across the spectrum. Right-click removes the nearest point. "
                "Use the graph toolbar to zoom or pan and choose the polynomial order. "
                + ("Fit and Save retains the solvent chirp without changing the signal."
                   if reference is not None else "Use Fit and Apply to correct the signal.")
            ),
            wraplength=1000,
            padding=8,
        ).grid(row=0, column=0, sticky="ew")

        controls = ttk.Frame(dlg, padding=(8, 0))
        controls.grid(row=1, column=0, sticky="ew")
        ttk.Label(controls, text="Polynomial order:").pack(side="left")
        order_var = tk.IntVar(value=2)
        ttk.Spinbox(controls, from_=1, to=4, width=4, textvariable=order_var).pack(
            side="left", padx=(5, 15)
        )
        status_var = tk.StringVar(value="Click at least three time-zero points for a quadratic fit.")
        ttk.Label(dlg, textvariable=status_var, wraplength=800, padding=(8, 4)).grid(
            row=5, column=0, sticky="ew",
        )

        # Display the same spectral units as the main graphs, but fit in the
        # original detector coordinates required by the processing model.
        if reference is not None:
            solvent_mode = self._solvent_active_view["mode"]
            full_display_axis, _ = reference.display_axis(solvent_mode)
            display_axis = full_display_axis[valid]
            spectral_quantity, spectral_units = {
                "Pixel": ("Pixel", "channel"), "Energy (eV)": ("Energy", "eV"),
                "Wavelength (nm)": ("Wavelength", "nm"),
            }[solvent_mode]
        else:
            display_axis = np.asarray(self.wavelength, dtype=float).reshape(-1)
        if display_axis.shape != pixels.shape:
            display_axis = pixels.copy()
            spectral_quantity, spectral_units = "Pixel", "channel"
        elif reference is None:
            spectral_quantity, spectral_units, _ = self._spectral_axis_metadata()
        display_order = np.argsort(display_axis)

        figure = Figure(figsize=(9.5, 6.2), dpi=100)
        axes = figure.add_subplot(111)
        finite = ta_data[np.isfinite(ta_data)]
        color_limit = float(np.nanpercentile(np.abs(finite), 99)) if finite.size else 1.0
        if not np.isfinite(color_limit) or color_limit == 0:
            color_limit = 1.0
        mesh = axes.pcolormesh(
            display_axis,
            times,
            ta_data,
            shading="auto",
            cmap="RdBu_r",
            norm=self._ta_map_color_norm(-color_limit, color_limit),
        )
        axes._lab_heatmap_data = (display_axis, times, ta_data)
        figure.colorbar(mesh, ax=axes, label="Transient Absorption / OD")
        axes.set(
            title="Select time zero — before the new chirp correction",
            xlabel=f"{spectral_quantity} ({spectral_units})",
            ylabel="Time delay / ps",
        )
        selected_points, = axes.plot([], [], "o", color="yellow", markeredgecolor="black", label="Selected points")
        fitted_curve, = axes.plot([], [], color="lime", linewidth=2.5, zorder=5, label="Polynomial fit")
        axes.legend(loc="best")

        canvas = FigureCanvasTkAgg(figure, master=dlg)
        canvas.get_tk_widget().grid(row=3, column=0, sticky="nsew", padx=8, pady=(4, 0))
        toolbar_frame = ttk.Frame(dlg)
        toolbar_frame.grid(row=4, column=0, sticky="ew", padx=8)
        NavigationToolbar2Tk(canvas, toolbar_frame, pack_toolbar=True).update()

        range_frame = ttk.LabelFrame(dlg, text="Correction View Range", padding=6)
        range_frame.grid(row=2, column=0, sticky="ew", padx=8, pady=4)
        range_vars = {}
        for column, (label, units, low, high) in enumerate((
            (spectral_quantity, spectral_units, np.min(display_axis), np.max(display_axis)),
            ("Time", "ps", np.min(times), np.max(times)),
            ("Color", "ΔA", -color_limit, color_limit),
        )):
            range_frame.grid_columnconfigure(column, weight=1)
            group = ttk.Frame(range_frame)
            group.grid(row=0, column=column, sticky="ew", padx=4)
            range_vars[label] = self._add_numeric_range_inputs(group, label, units, low, high)

        def sync_view_fields():
            for label, limits in ((spectral_quantity, sorted(axes.get_xlim())),
                                  ("Time", sorted(axes.get_ylim())), ("Color", mesh.get_clim())):
                for variable, value in zip(range_vars[label], limits):
                    variable.set(f"{value:.8g}")

        def apply_view():
            try:
                limits = {}
                for label, variables in range_vars.items():
                    low, high = (float(variable.get()) for variable in variables)
                    if not np.all(np.isfinite([low, high])) or low >= high:
                        raise ValueError(f"{label}: enter finite Min < Max.")
                    limits[label] = (low, high)
            except ValueError as exc:
                status_var.set(f"Invalid view range: {exc}")
                return
            axes.set_xlim(*limits[spectral_quantity])
            axes.set_ylim(*limits["Time"])
            mesh.set_norm(self._ta_map_color_norm(*limits["Color"]))
            sync_view_fields()
            canvas.draw_idle()

        def use_main_map_view():
            source_axes = self.solvent_ax if reference is not None else self.map_ax
            if not source_axes.collections:
                status_var.set("Plot the main 2D map first to copy its view ranges.")
                return
            axes.set_xlim(*source_axes.get_xlim())
            axes.set_ylim(*source_axes.get_ylim())
            mesh.set_norm(self._ta_map_color_norm(*source_axes.collections[0].get_clim()))
            sync_view_fields()
            canvas.draw_idle()

        point_x = reference.points[:, 0].tolist() if reference is not None else []
        point_y = reference.points[:, 1].tolist() if reference is not None else []
        if reference is not None and reference.coefficients.size:
            order_var.set(reference.coefficients.size - 1)
        fit_coefficients = None

        def redraw_points():
            selected_points.set_data(np.interp(point_x, pixels, display_axis), point_y)
            canvas.draw_idle()

        def clear_fit():
            nonlocal fit_coefficients
            fit_coefficients = None
            fitted_curve.set_data([], [])
            canvas.draw_idle()

        def fit_points(show_errors=True):
            nonlocal fit_coefficients
            clear_fit()
            try:
                degree = int(order_var.get())
            except (TypeError, ValueError, tk.TclError):
                if show_errors:
                    status_var.set("Polynomial order must be an integer from 1 through 4.")
                return False
            if degree < 1 or degree > 4:
                status_var.set("Polynomial order must be from 1 through 4.")
                return False
            if len(point_x) < degree + 1 or len(set(point_x)) < degree + 1:
                status_var.set(f"Select at least {degree + 1} points with distinct pixel positions.")
                return False
            try:
                fit_coefficients = TAExperiment.fitDispersionCoefficients(point_x, point_y, degree)
            except ValueError as exc:
                status_var.set(str(exc))
                return False
            if is_soliton:
                # The Soliton processor always expects a4 through a0.
                fit_coefficients = np.pad(fit_coefficients, (5 - fit_coefficients.size, 0))
            fit_pixels = np.linspace(pixels.min(), pixels.max(), 600)
            fit_y = np.polyval(fit_coefficients, fit_pixels)
            fitted_curve.set_data(np.interp(fit_pixels, pixels, display_axis), fit_y)
            coefficient_text = ", ".join(f"{value:.6g}" for value in fit_coefficients)
            status_var.set(f"Order {degree} fit: [{coefficient_text}]")
            canvas.draw_idle()
            return True

        def on_map_click(event):
            if event.inaxes is not axes or event.xdata is None or event.ydata is None:
                return
            # Ignore map clicks while the toolbar's pan or zoom mode is active.
            toolbar = getattr(canvas, "toolbar", None)
            if toolbar is not None and getattr(toolbar, "mode", ""):
                return
            if event.button not in (1, 3):
                return
            clicked_pixel = float(np.interp(
                event.xdata, display_axis[display_order], pixels[display_order],
            ))
            clear_fit()
            if event.button == 1:
                point_x.append(clicked_pixel)
                point_y.append(float(event.ydata))
                status_var.set(f"{len(point_x)} point(s) selected.")
            elif event.button == 3 and point_x:
                x_scale = float(np.ptp(pixels)) or 1.0
                y_scale = float(np.ptp(times)) or 1.0
                distances = [
                    ((x - clicked_pixel) / x_scale) ** 2 + ((y - event.ydata) / y_scale) ** 2
                    for x, y in zip(point_x, point_y)
                ]
                nearest = int(np.argmin(distances))
                point_x.pop(nearest)
                point_y.pop(nearest)
                status_var.set(f"{len(point_x)} point(s) selected.")
            fit_points(show_errors=False)
            redraw_points()

        def reset_points():
            point_x.clear()
            point_y.clear()
            clear_fit()
            status_var.set("Selection cleared.")
            redraw_points()

        def show_near_zero():
            low = max(float(np.nanmin(times)), -2.0)
            high = min(float(np.nanmax(times)), 2.0)
            if low < high:
                axes.set_ylim(low, high)
                sync_view_fields()
                canvas.draw_idle()

        def show_full_range():
            axes.set_xlim(float(np.min(display_axis)), float(np.max(display_axis)))
            axes.set_ylim(float(np.nanmin(times)), float(np.nanmax(times)))
            sync_view_fields()
            canvas.draw_idle()

        def apply_fit():
            # Refit here so a last-minute polynomial-order change is honored.
            if not fit_points():
                return
            self._update_status("Applying interactive dispersion correction...")
            try:
                if reference is not None:
                    self._save_solvent_fit(reference, fit_coefficients, np.column_stack((point_x, point_y)))
                elif is_soliton:
                    dat.chirpCorrectionSoliton_SC(fit_coefficients)
                else:
                    dat.correctDispersion(fit_coefficients)
            except Exception as exc:
                status_var.set(f"Correction failed: {exc}")
                self._update_status("Error during dispersion correction.")
                return
            dlg.destroy()
            if reference is None:
                self._refresh_dat("Interactive dispersion correction applied.")

        canvas.mpl_connect("button_press_event", on_map_click)
        order_var.trace_add("write", lambda *_: (fit_points(show_errors=False), redraw_points()))
        axes.callbacks.connect("xlim_changed", lambda _: sync_view_fields())
        axes.callbacks.connect("ylim_changed", lambda _: sync_view_fields())
        sync_view_fields()
        show_near_zero()
        if reference is not None:
            use_main_map_view()
            fit_points(show_errors=False)
            redraw_points()

        btn_frame = ttk.Frame(dlg)
        btn_frame.grid(row=6, column=0, sticky="ew", pady=8, padx=8)
        ttk.Button(btn_frame, text="Cancel", command=dlg.destroy).pack(side="right", padx=4)
        ttk.Button(btn_frame, text="Fit and Save" if reference is not None else "Fit and Apply",
                   command=apply_fit).pack(side="right", padx=4)
        ttk.Button(btn_frame, text="Fit", command=fit_points).pack(side="right", padx=4)
        ttk.Button(btn_frame, text="Reset Points", command=reset_points).pack(side="right", padx=4)
        view_buttons = ttk.Frame(range_frame)
        view_buttons.grid(row=1, column=0, columnspan=3, sticky="ew", pady=(6, 0))
        ttk.Button(view_buttons, text="Re-graph", command=apply_view).pack(side="left", padx=4)
        ttk.Button(view_buttons, text="Full Delay Range", command=show_full_range).pack(side="left", padx=4)
        ttk.Button(view_buttons, text="Near Time Zero", command=show_near_zero).pack(side="left", padx=4)
        ttk.Button(view_buttons, text="Use Solvent Map Ranges" if reference is not None else "Use Main Map Ranges",
                   command=use_main_map_view).pack(side="left", padx=4)
        dlg.bind("<Escape>", lambda event: dlg.destroy())

    def _open_soliton_chirp_dialog(self):
        """Apply the five-coefficient Soliton chirp polynomial."""
        default_coeffs = [0.0] * 5
        try:
            loaded_coeffs = np.asarray(
                self._get_working_dat().chirpCorrectionCoefficients, dtype=float
            ).reshape(-1)
            if loaded_coeffs.size == 5 and np.all(np.isfinite(loaded_coeffs)):
                default_coeffs = loaded_coeffs.tolist()
        except Exception:
            # A newly loaded object may not yet expose coefficients; zeros are the
            # documented no-correction default for this class.
            pass

        dlg = tk.Toplevel(self)
        dlg.title("Soliton Chirp Correction")
        dlg.transient(self)
        make_dialog_modal(dlg)
        dlg.minsize(650, 240)

        ttk.Label(
            dlg,
            text=(
                "Enter five chirp coefficients a4, a3, a2, a1, a0.\n"
                "The Soliton correction is a4·pixel⁴ + a3·pixel³ + a2·pixel² + a1·pixel + a0 (ps).\n"
                "All zeros keeps the unshifted, background-subtracted data."
            ),
            wraplength=620,
            padding=8,
        ).pack(anchor="w")

        entry_var = tk.StringVar(value=", ".join(f"{value:.12g}" for value in default_coeffs))
        entry = ttk.Entry(dlg, textvariable=entry_var, width=78)
        entry.pack(padx=8, pady=6, fill="x")
        entry.focus_set()
        status_lbl = ttk.Label(dlg, text="", foreground="red")
        status_lbl.pack(anchor="w", padx=8)

        btn_frame = ttk.Frame(dlg)
        btn_frame.pack(fill="x", pady=10, padx=8, side="bottom")

        def on_apply(event=None):
            try:
                coeffs = [float(value) for value in entry_var.get().replace(",", " ").split()]
                if len(coeffs) != 5 or not np.all(np.isfinite(coeffs)):
                    raise ValueError("Enter exactly five finite numbers.")
            except ValueError as exc:
                status_lbl.config(text=f"Invalid coefficients: {exc}")
                return

            self._update_status("Applying Soliton chirp correction...")
            try:
                self._get_working_dat().chirpCorrectionSoliton_SC(coeffs)
                dlg.destroy()
                self._refresh_dat("Soliton chirp correction applied.")
            except Exception as exc:
                status_lbl.config(text=f"Correction failed: {exc}", wraplength=620)
                self._update_status("Error during Soliton chirp correction.")

        ttk.Button(btn_frame, text="Cancel", command=dlg.destroy).pack(side="right", padx=6)
        ttk.Button(btn_frame, text="Apply", command=on_apply).pack(side="right")
        dlg.bind("<Return>", on_apply)
        dlg.bind("<Escape>", lambda event: dlg.destroy())

    def _update_status(self, msg):
        """Helper to update status label and force UI refresh."""
        self.status_label.config(text=f"Status: {msg}")
        self.update_idletasks()

    def _refresh_dat(self, success_msg):
        """
        Refresh Python-side arrays from the current experiment object.
        Works for both old TAExperiment and new SolitonTAExperimentSelfContained.
        """
        try:
            map_view = None
            if self.map_ax.collections:
                map_view = (self.map_ax.get_xlim(), self.map_ax.get_ylim())
            trace_views = {}
            for name, ax in (("time", self.ax_time), ("wavelength", self.ax_wl)):
                if len(ax.lines) > 1:
                    trace_views[name] = (ax.get_xlim(), ax.get_ylim())
            manual_signal_range = getattr(self, "time_trace_manual_signal_range", None)
            fitting_title = self.fitting_ta_ax.get_title()

            self._pull_current_dat_arrays()

            if hasattr(self, "update_2d_map"):
                self.update_2d_map()
                if map_view is not None:
                    self.map_ax.set_xlim(*map_view[0])
                    self.map_ax.set_ylim(*map_view[1])
                    self.canvas_tab2.draw_idle()

            # Refresh signal values while preserving the pre-correction view.
            if "time" in trace_views:
                self.plot_time_slices()
                self.time_trace_manual_signal_range = manual_signal_range
                self.ax_time.set_xlim(*trace_views["time"][0])
                self.ax_time.set_ylim(*trace_views["time"][1])
                self.canvas_time.draw_idle()
            if "wavelength" in trace_views:
                self.plot_wavelength_slices()
                self.ax_wl.set_xlim(*trace_views["wavelength"][0])
                self.ax_wl.set_ylim(*trace_views["wavelength"][1])
                self.canvas_wl.draw_idle()

            # Replotting both tabs must not switch which TA graph is shown in
            # Fitting, or copy its temporary autoscaled limits.
            for name, ax in (("time", self.ax_time), ("wavelength", self.ax_wl)):
                if name in trace_views and ax.get_title() == fitting_title:
                    self._update_fitting_ta_chart(ax)
                    break

            self._update_status(success_msg)
            logging.getLogger("LabInterface").info(success_msg)

        except Exception as e:
            logging.getLogger("LabInterface").exception("Experiment refresh failed")
            messagebox.showerror(
                "Processing Error",
                f"Could not refresh experiment data:\n{e}", parent=self
            )
            self._update_status("Error refreshing experiment data.")
            
    def on_closing(self):
        if messagebox.askokcancel("Quit", "Do you want to quit?", parent=self):
            if self.solvent_window is not None and self.solvent_window.winfo_exists():
                self._close_solvent_page()
                if self.solvent_window is not None:
                    return
            self.destroy()

    def report_callback_exception(self, exc_type, exc_value, traceback):
        """Make button failures visible in a windowed bundle with no console."""
        folder = configure_diagnostics()
        logging.getLogger("LabInterface").error(
            "Unhandled Tk callback", exc_info=(exc_type, exc_value, traceback))
        if getattr(self, "_closing", False):
            return
        detail = f"\nLocal diagnostics: {folder}" if folder else ""
        if hasattr(self, "status_label"):
            self.status_label.config(text=f"Status: Action failed: {exc_value}")
        messagebox.showerror("Action failed", f"{exc_value}\n\nPlease report this directly to the application owner.{detail}", parent=self)

    def destroy(self):
        self._closing = True
        pending = getattr(self, "_layout_after_id", None)
        if pending is not None:
            self.after_cancel(pending)
            self._layout_after_id = None
        super().destroy()


def main(argv=None):
    configure_diagnostics()
    install_exception_handler()
    argv = sys.argv[1:] if argv is None else argv
    if "--smoke-test" in argv:
        import argparse
        from imports.AppSmokeTest import run_smoke_test
        parser = argparse.ArgumentParser(description="Exercise the application and exit.")
        parser.add_argument("--smoke-test", action="store_true")
        parser.add_argument("--smoke-output", required=True)
        args = parser.parse_args(argv)
        return run_smoke_test(PsTAAnalysisApp, args.smoke_output)
    if sys.platform == "win32":
        try:
            from ctypes import windll
            windll.shcore.SetProcessDpiAwareness(1)
        except (AttributeError, OSError):
            pass
    app = PsTAAnalysisApp()
    app.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
