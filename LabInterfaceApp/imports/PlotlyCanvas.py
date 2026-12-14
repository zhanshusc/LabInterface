"""Plotly rendering for every existing Tk graph, retaining the plotting models."""
from contextlib import nullcontext
import base64
import ctypes
import hashlib
import json
import logging
from pathlib import Path, PurePosixPath
import shutil
import sys
import tempfile
import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from uuid import uuid4
import weakref

import numpy as np
from matplotlib import colormaps
from matplotlib.backend_bases import MouseEvent
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import QuadMesh, PathCollection
from matplotlib.colors import to_hex

def _bundled_macos_tk_binary(bundle_root):
    """Find the Tk binary collected into a frozen macOS app bundle."""
    root = Path(bundle_root)
    frameworks = [root / "Tk.framework", *sorted(root.rglob("Tk.framework"))]
    for framework in frameworks:
        candidates = [framework / "Tk", *sorted((framework / "Versions").glob("*/Tk"))]
        for candidate in candidates:
            if candidate.is_file():
                return str(candidate)
    for candidate in sorted(root.rglob("libtk*.dylib")):
        if candidate.is_file():
            return str(candidate)
    raise RuntimeError(f"Bundled macOS Tk library not found under {root}")


def _loaded_macos_tk_binary():
    """Return the Tk image already loaded by tkinter, including dyld cache images."""
    process = ctypes.CDLL(None)
    image_count = process._dyld_image_count
    image_count.restype = ctypes.c_uint32
    image_name = process._dyld_get_image_name
    image_name.argtypes = (ctypes.c_uint32,)
    image_name.restype = ctypes.c_char_p
    for index in range(image_count()):
        raw_name = image_name(index)
        if not raw_name:
            continue
        name = raw_name.decode("utf-8", errors="surrogateescape")
        path = PurePosixPath(name)
        if "Tk.framework" in path.parts or (path.name.lower().startswith("libtk") and path.suffix == ".dylib"):
            return name
    raise RuntimeError("Tk is not among the loaded macOS images")


def _prepare_frozen_macos_tk():
    if sys.platform != "darwin" or not getattr(sys, "frozen", False):
        return
    from tkwry import _parent
    if getattr(_parent, "_labinterface_frozen_tk_lookup", False):
        return
    original = _parent._mac_libtk_path

    def locate(tcl_library):
        try:
            return original(tcl_library)
        except RuntimeError:
            # PyInstaller rewrites Tcl's library path to _tcl_data. The Tk
            # image may be bundled or supplied by the macOS shared cache.
            if Path(tcl_library).name != "_tcl_data":
                raise
            try:
                return _bundled_macos_tk_binary(sys._MEIPASS)
            except RuntimeError:
                return _loaded_macos_tk_binary()

    _parent._mac_libtk_path = locate
    _parent._labinterface_frozen_tk_lookup = True


_runtimes = weakref.WeakKeyDictionary()
PALETTE = ["#0033cc", "#d00000", "#001866", "#780000", "#0066ff", "#ff1a00"]


def plain(values):
    array = np.ma.asarray(values, dtype=float).filled(np.nan)
    clean = array.astype(object)
    clean[~np.isfinite(array)] = None
    return clean.tolist()


def strong_diverging_colorscale(norm=None):
    """Matplotlib RdBu_r hues with a harder transition out of neutral white."""
    stops = np.linspace(0, 1, 257)
    if norm is not None:
        physical = np.asarray(norm.inverse(stops), dtype=float)
        positions = (physical - norm.vmin) / (norm.vmax - norm.vmin)
    else:
        positions = stops
    lookup = .5 + .5 * np.sign(stops - .5) * np.abs(2 * stops - 1) ** .55
    cmap = colormaps["RdBu_r"]
    return [[float(np.clip(position, 0, 1)), to_hex(cmap(float(value)))]
            for position, value in zip(positions, lookup)]


def _coordinates(axis, values):
    values = np.ma.asarray(values, dtype=float).filled(np.nan)
    if axis.get_scale() == "symlog":
        values = axis.get_transform().transform(values)
    elif axis.get_scale() == "log":
        values = np.where(values > 0, values, np.nan)
    return plain(values)


def _cell_centers(edges):
    edges = np.asarray(edges, dtype=float)
    centers = np.empty(edges.size - 1)
    centers[0] = (edges[0] + edges[1]) / 2
    for index in range(1, centers.size):
        centers[index] = 2 * edges[index] - centers[index - 1]
    return centers


def _axis(axis, limits, title, domain, anchor):
    result = dict(title=dict(text=title), domain=domain, anchor=anchor,
                  automargin=True, showline=True, linecolor="#111111", linewidth=1,
                  gridcolor="#d4d4d4", zerolinecolor="#555555", ticks="outside",
                  showticklabels=any(label.get_visible() for label in axis.get_ticklabels()))
    scale = axis.get_scale()
    if scale == "log":
        result.update(type="log", range=plain(np.log10(np.maximum(limits, 1e-300))))
    else:
        result.update(type="linear", range=_coordinates(axis, limits))
    if scale == "symlog":
        ticks = np.asarray(axis.get_majorticklocs(), dtype=float)
        ticks = ticks[(ticks >= min(limits)) & (ticks <= max(limits))]
        result.update(tickmode="array", tickvals=_coordinates(axis, ticks),
                      ticktext=[f"{value:.4g}" for value in ticks])
    return result


def figure_spec(figure):
    axes = [ax for ax in figure.axes if ax.get_label() != "<colorbar>" and getattr(ax, "_colorbar", None) is None]
    layout = dict(paper_bgcolor="#ffffff", plot_bgcolor="#ffffff",
                  font=dict(family="Segoe UI, sans-serif", color="#111111", size=12),
                  margin=dict(l=65, r=35, t=55, b=55), dragmode="zoom", hovermode="closest",
                  legend=dict(x=1, y=1, xanchor="right", yanchor="top", bgcolor="rgba(255,255,255,.92)",
                              bordercolor="#111111", borderwidth=1), annotations=[], shapes=[])
    data = []
    if not axes:
        return dict(data=[], layout=layout)
    boxes = [ax.get_position() for ax in axes]
    left, right = min(box.x0 for box in boxes), max(box.x1 for box in boxes)
    bottom, top = min(box.y0 for box in boxes), max(box.y1 for box in boxes)
    color_index = 0
    for index, (ax, box) in enumerate(zip(axes, boxes)):
        suffix = str(index + 1) if index else ""
        xref, yref = "x" + suffix, "y" + suffix
        xdomain = [(box.x0 - left) / max(right - left, 1e-9), (box.x1 - left) / max(right - left, 1e-9)]
        ydomain = [(box.y0 - bottom) / max(top - bottom, 1e-9), (box.y1 - bottom) / max(top - bottom, 1e-9)]
        layout["xaxis" + suffix] = _axis(ax.xaxis, ax.get_xlim(), ax.get_xlabel(), xdomain, yref)
        layout["yaxis" + suffix] = _axis(ax.yaxis, ax.get_ylim(), ax.get_ylabel(), ydomain, xref)
        for prior, other in enumerate(axes[:index]):
            if ax.get_shared_x_axes().joined(ax, other):
                layout["xaxis" + suffix]["matches"] = "x" + (str(prior + 1) if prior else "")
                break
        if ax.get_title():
            layout["annotations"].append(dict(text=ax.get_title(), x=xdomain[0], y=ydomain[1] + .025,
                xref="paper", yref="paper", xanchor="left", yanchor="bottom", showarrow=False,
                font=dict(size=13, color="#111111")))
        for collection in ax.collections:
            if isinstance(collection, QuadMesh):
                source = getattr(ax, "_lab_heatmap_data", None)
                if source is not None:
                    x, y, z = source
                else:
                    coordinates = collection.get_coordinates()
                    x = _cell_centers(coordinates[0, :, 0])
                    y = _cell_centers(coordinates[:, 0, 1])
                    z = np.asarray(collection.get_array()).reshape(len(y), len(x))
                data.append(dict(type="heatmap", x=_coordinates(ax.xaxis, x), y=_coordinates(ax.yaxis, y),
                    z=plain(z), xaxis=xref, yaxis=yref,
                    zmin=float(collection.norm.vmin), zmax=float(collection.norm.vmax),
                    zsmooth=False, colorscale=strong_diverging_colorscale(collection.norm),
                    showscale=collection.colorbar is not None,
                    colorbar=dict(title=dict(text="ΔA"), thickness=16, outlinecolor="#111111", outlinewidth=1),
                    meta=dict(axis=index, raw_x=plain(x), raw_y=plain(y)), hovertemplate=f"{ax.get_xlabel()}: %{{customdata[0]:.6g}}<br>{ax.get_ylabel()}: %{{customdata[1]:.6g}}<br>ΔA: %{{z:.6g}}<extra></extra>"))
            elif isinstance(collection, PathCollection):
                offsets = np.asarray(collection.get_offsets())
                if offsets.size:
                    data.append(dict(type="scatter", mode="markers", x=_coordinates(ax.xaxis, offsets[:, 0]),
                        y=_coordinates(ax.yaxis, offsets[:, 1]), xaxis=xref, yaxis=yref,
                        customdata=plain(offsets), marker=dict(color="#d00000", size=8, line=dict(color="#111111", width=1)),
                        name=collection.get_label(), showlegend=not collection.get_label().startswith("_"), meta=dict(axis=index)))
        for line_index, line in enumerate(ax.lines):
            x, y = np.asarray(line.get_xdata(orig=False)), np.asarray(line.get_ydata(orig=False))
            if not x.size or x.size != y.size or line.get_gid() == "lab-inspector":
                continue
            if line.get_transform() != ax.transData:
                if np.all(x == x[0]) and len(x) == 2:
                    layout["shapes"].append(dict(type="line", xref=xref, yref=yref + " domain", x0=_coordinates(ax.xaxis, [x[0]])[0],
                        x1=_coordinates(ax.xaxis, [x[0]])[0], y0=0, y1=1, line=dict(color="#333333", width=1, dash="dash")))
                elif np.all(y == y[0]) and len(y) == 2:
                    layout["shapes"].append(dict(type="line", xref=xref + " domain", yref=yref, x0=0, x1=1,
                        y0=_coordinates(ax.yaxis, [y[0]])[0], y1=_coordinates(ax.yaxis, [y[0]])[0], line=dict(color="#555555", width=1, dash="dash")))
                continue
            label = line.get_label()
            named = bool(label and not label.startswith("_"))
            color = PALETTE[color_index % len(PALETTE)]
            color_index += 1
            style, marker = line.get_linestyle(), line.get_marker()
            has_line = style not in ("None", "none", "", " ")
            has_marker = marker not in ("None", "none", None, "", " ")
            data.append(dict(type="scatter", x=_coordinates(ax.xaxis, x), y=_coordinates(ax.yaxis, y),
                customdata=plain(np.column_stack((x, y))), xaxis=xref, yaxis=yref,
                mode="lines+markers" if has_line and has_marker else "lines" if has_line else "markers",
                line=dict(color=color, width=max(float(line.get_linewidth()), 1.8), dash="dash" if style in ("--", "-.") else "dot" if style == ":" else "solid"),
                marker=dict(color=color, size=max(float(line.get_markersize()), 3)), opacity=1,
                name=label if named else "Trace", showlegend=named,
                visible=True if line.get_visible() else "legendonly", meta=dict(axis=index, line=line_index),
                hovertemplate=f"{ax.get_xlabel() or 'X'}: %{{customdata[0]:.6g}}<br>{ax.get_ylabel() or 'Y'}: %{{customdata[1]:.6g}}<extra>%{{fullData.name}}</extra>"))
        for text in ax.texts:
            if text.get_gid() == "lab-inspector" or not text.get_visible() or not text.get_text():
                continue
            position = text.get_position()
            if text.get_transform() == ax.transAxes:
                layout["annotations"].append(dict(text=text.get_text().replace("\n", "<br>"),
                    x=xdomain[0] + position[0] * (xdomain[1] - xdomain[0]),
                    y=ydomain[0] + position[1] * (ydomain[1] - ydomain[0]),
                    xref="paper", yref="paper", showarrow=False, font=dict(size=11, color="#111111"),
                    xanchor={"left": "left", "right": "right"}.get(text.get_ha(), "center")))
    return dict(data=data, layout=layout)


class _PlotlyRuntime:
    """One shared local asset tree and browser session per Tk application."""
    def __init__(self, root):
        from plotly.offline import get_plotlyjs
        from tkwry import WebSession
        self.root, self.closed = root, False
        self.temporary = tempfile.TemporaryDirectory(prefix="labinterface-plotly-", ignore_cleanup_errors=True)
        self.assets = Path(self.temporary.name) / "assets"
        self.assets.mkdir()
        source = Path(__file__).with_name("plotly_web")
        shutil.copyfile(source / "figure.html", self.assets / "index.html")
        shutil.copyfile(source / "figure.js", self.assets / "figure.js")
        (self.assets / "plotly.min.js").write_text(get_plotlyjs(), encoding="utf-8")
        self.session = WebSession(ephemeral=True)
        root.bind("<Destroy>", self._destroy, add="+")

    def _destroy(self, event):
        if event.widget is not self.root or self.closed:
            return
        self.closed = True
        try:
            self.session.close()
        except Exception:
            logging.getLogger("LabInterface").exception("WebView session cleanup failed")
        self.temporary.cleanup()
        _runtimes.pop(self.root, None)


def _runtime(root):
    current = _runtimes.get(root)
    if current is None:
        current = _runtimes[root] = _PlotlyRuntime(root)
    return current


class PlotlyFigureCanvas(FigureCanvasAgg):
    def __init__(self, figure=None, master=None, **kwargs):
        super().__init__(figure)
        self._widget = ttk.Frame(master)
        self._widget._plotly_canvas = self
        self._closed = self._ready = False
        self._idle_draw_id = self._render_after = self._capture_timeout = None
        self._capture = None
        self._capture_sent = False
        self._identity = uuid4().hex
        self._web = None
        self._revision = 0
        self.rendered_revision = -1
        self.last_error = None
        self.rendered_traces = 0
        self._digest = None
        self._dirty = True
        self.interaction = self
        self._widget.bind("<Map>", self._mapped, add="+")
        self._widget.bind("<Destroy>", self._destroy, add="+")

    @property
    def ready(self):
        return self._ready and not self._dirty and self._render_after is None and self.rendered_revision == self._revision

    def get_tk_widget(self):
        return self._widget

    def clear_hover(self, *args, **kwargs):
        # Compatibility with old graph callbacks; Plotly owns its hover layer.
        return None

    def _mapped(self, event):
        if event.widget is not self._widget or self._closed:
            return
        if self._web is None:
            try:
                _prepare_frozen_macos_tk()
                from tkwry import WebView
                self._runtime = _runtime(self._widget._root())
                self._assets = self._runtime.assets
                self._write()
                self._web = WebView(self._widget, app=self._assets, session=self._runtime.session,
                    initialization_script=f"window.plotlyFigureId={json.dumps(self._identity)};",
                    on_ipc=self._message, on_creation_failed=self._error,
                    on_callback_error=self._error, default_context_menus=False)
            except Exception as error:
                self._error(error)
        else:
            self._request_render()

    def _error(self, error):
        self.last_error = str(error)
        logging.getLogger("LabInterface").error("Plotly graph: %s", error)
        self._fail_capture(RuntimeError(str(error)))
        if self._closed:
            return
        root = self._widget._root()
        if hasattr(root, "_update_status") and not getattr(root, "_closing", False):
            root._update_status(f"Graph failed: {error}. Please report this directly to the application owner.")
        if not hasattr(self, "_error_label"):
            self._error_label = ttk.Label(self._widget, text=f"Graph could not load: {error}\nPlease report this directly to the application owner.", wraplength=500)
            self._error_label.pack(padx=15, pady=15)

    def draw(self):
        if self._closed:
            return
        # Resolve layout/transforms without rasterizing the graph a second time.
        renderer = self.get_renderer()
        with renderer._draw_disabled():
            self.figure.draw(renderer)
        self._dirty = True
        self._request_render()

    def draw_idle(self):
        if not self._closed and self._idle_draw_id is None:
            def draw():
                self._idle_draw_id = None
                self.draw()
            self._idle_draw_id = self._widget.after_idle(draw)

    def _cancel(self, name):
        pending = getattr(self, name)
        if pending is not None:
            try:
                self._widget.after_cancel(pending)
            except tk.TclError:
                pass
            setattr(self, name, None)

    def _request_render(self):
        if self._closed or self._web is None or not self._widget.winfo_ismapped():
            return
        self._cancel("_render_after")
        self._render_after = self._widget.after(80, self._render)

    def _write(self):
        spec = figure_spec(self.figure)
        views = {key: value for key, value in spec["layout"].items() if key.startswith(("xaxis", "yaxis"))}
        spec["layout"]["uirevision"] = hashlib.sha256(json.dumps(views, sort_keys=True).encode()).hexdigest()
        payload = json.dumps(spec, allow_nan=False, separators=(",", ":"))
        digest = hashlib.sha256(payload.encode()).digest()
        if digest != self._digest:
            self._revision += 1
            spec["revision"] = self._revision
            file = self._assets / (self._identity + ".json")
            temporary = file.with_suffix(".tmp")
            temporary.write_text(json.dumps(spec, allow_nan=False, separators=(",", ":")), encoding="utf-8")
            temporary.replace(file)
            self._digest = digest
        self._dirty = False

    def _render(self):
        self._render_after = None
        if self._closed or not self._widget.winfo_ismapped():
            return
        try:
            self._write()
            if self._ready and self.rendered_revision != self._revision:
                self._web.eval_js("window.plotlyCanvas.reload()", on_error=self._error)
            elif self.ready:
                self._start_capture()
        except Exception as error:
            self._error(error)

    def _axes(self):
        return [ax for ax in self.figure.axes if ax.get_label() != "<colorbar>" and getattr(ax, "_colorbar", None) is None]

    def _message(self, raw):
        if self._closed:
            return
        try:
            message = json.loads(raw)
            action = message.get("action")
            if action == "ready":
                self._ready = True
                self.rendered_revision = int(message["revision"])
                self.rendered_traces = int(message["traces"])
                if self._dirty or self.rendered_revision != self._revision:
                    self._request_render()
                else:
                    self._start_capture()
            elif action == "click" and message.get("revision") == self._revision:
                ax = self._axes()[int(message["axis"])]
                xvalue, yvalue = float(message["x"]), float(message["y"])
                if np.isfinite([xvalue, yvalue]).all():
                    x, y = ax.transData.transform((xvalue, yvalue))
                    button = int(message.get("button", 1))
                    if button in (1, 3):
                        event = MouseEvent("button_press_event", self, x, y, button=button)
                        # Plotly already identified the data point. Agg's hit test can
                        # disagree with WebView coordinates on high-DPI displays.
                        event.inaxes, event.xdata, event.ydata = ax, xvalue, yvalue
                        self.callbacks.process("button_press_event", event)
            elif action == "view" and message.get("revision") == self._revision:
                for item in message["axes"]:
                    ax = self._axes()[int(item["axis"])]
                    for name in ("x", "y"):
                        values = np.asarray(item[name], dtype=float)
                        axis = getattr(ax, name + "axis")
                        if axis.get_scale() == "symlog":
                            values = axis.get_transform().inverted().transform(values)
                        elif axis.get_scale() == "log":
                            values = 10. ** values
                        if np.all(np.isfinite(values)) and values[0] != values[1]:
                            getattr(ax, "set_" + name + "lim")(values)
            elif action == "visibility" and message.get("revision") == self._revision:
                for item in message["traces"]:
                    if item.get("line") is not None:
                        self._axes()[item["axis"]].lines[item["line"]].set_visible(item["visible"])
            elif action == "png" and self._capture is not None and message.get("token") == self._capture[0]:
                data = base64.b64decode(message["image"].split(",", 1)[1], validate=True)
                if not data.startswith(b"\x89PNG\r\n\x1a\n"):
                    raise ValueError("The graph renderer did not return a PNG")
                callback = self._capture[1]
                self._capture = None
                self._cancel("_capture_timeout")
                callback(data)
            elif action == "error":
                self._error(message.get("message"))
        except Exception as error:
            self._error(error)

    def capture_png(self, callback, *, on_error=None):
        if self._capture is not None:
            raise RuntimeError("A PNG export is already in progress")
        if self._web is None or self._closed:
            raise RuntimeError("Open the graph before exporting it")
        self._capture = (uuid4().hex, callback, on_error)
        self._capture_sent = False
        self._capture_timeout = self._widget.after(15000, lambda: self._fail_capture(TimeoutError("PNG export timed out")))
        if self.ready:
            self._start_capture()
        else:
            self._request_render()

    def _start_capture(self):
        if self._capture is not None and not self._capture_sent:
            self._capture_sent = True
            token = self._capture[0]
            self._web.eval_js(f"window.plotlyCanvas.capture({json.dumps(token)})", on_error=self._error)

    def _fail_capture(self, error):
        capture, self._capture = self._capture, None
        self._cancel("_capture_timeout")
        if capture is not None and capture[2] is not None:
            capture[2](error)

    def command(self, script):
        if self._ready and not self._closed:
            self._web.eval_js(script, on_error=self._error)

    def _destroy(self, event):
        if event.widget is self._widget:
            self._closed = True
            self._fail_capture(RuntimeError("Graph closed before PNG export completed"))
            for name in ("_idle_draw_id", "_render_after"):
                self._cancel(name)
            if self._web is not None:
                self._web.destroy()
            if hasattr(self, "_assets"):
                (self._assets / (self._identity + ".json")).unlink(missing_ok=True)


def export_plotly_canvases(path, canvases, on_saved=None, on_error=None):
    from io import BytesIO
    from PIL import Image
    if not canvases:
        raise ValueError("There are no graphs to export")
    images = []
    def failed(error):
        logging.getLogger("LabInterface").error("PNG export failed: %s", error)
        if on_error is not None:
            on_error(error)
    def capture(index):
        try:
            if index == len(canvases):
                combined = Image.new("RGB", (max(image.width for image in images), sum(image.height for image in images)), "white")
                top = 0
                for image in images:
                    combined.paste(image, ((combined.width - image.width) // 2, top))
                    top += image.height
                with BytesIO() as buffer:
                    combined.save(buffer, format="PNG")
                    Path(path).write_bytes(buffer.getvalue())
                if on_saved:
                    on_saved()
                return
            def received(data):
                with Image.open(BytesIO(data)) as image:
                    images.append(image.convert("RGB"))
                capture(index + 1)
            canvases[index].capture_png(received, on_error=failed)
        except Exception as error:
            failed(error)
    capture(0)


class PlotlyNavigationToolbar(ttk.Frame):
    """Compatibility toolbar for solvent/chirp dialogs; the charts use Plotly."""
    def __init__(self, canvas, parent, pack_toolbar=True, **kwargs):
        super().__init__(parent)
        self.canvas, self.mode = canvas, ""
        canvas.toolbar = self
        for label, callback in (("Reset", self.home), ("Pan", self.pan), ("Box zoom", self.zoom), ("Save PNG", self.save_figure)):
            ttk.Button(self, text=label, command=callback).pack(side="left", padx=3)
        if pack_toolbar:
            self.pack(fill="x")

    def _wait_cursor_for_draw_cm(self):
        return nullcontext()

    def home(self):
        self.canvas.command("window.plotlyCanvas.reset()")

    def pan(self):
        self.mode = "" if self.mode == "pan" else "pan"
        self.canvas.command("Plotly.relayout('plot'," + json.dumps({"dragmode": self.mode or "zoom"}) + ")")

    def zoom(self):
        self.mode = ""
        self.canvas.command("Plotly.relayout('plot',{dragmode:'zoom'})")

    def save_figure(self):
        path = filedialog.asksaveasfilename(parent=self, defaultextension=".png", filetypes=[("PNG image", "*.png")])
        if path:
            export_plotly_canvases(path, [self.canvas], on_error=lambda error: messagebox.showerror("PNG export", str(error), parent=self))
