from __future__ import annotations

import json
import math
import re
import threading
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from tkinter import (
    BooleanVar,
    DoubleVar,
    END,
    IntVar,
    StringVar,
    Tk,
    Toplevel,
    filedialog,
    messagebox,
    ttk,
)

import matplotlib

matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io as sio
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.widgets import SpanSelector
from scipy import signal


RAW_DIR = Path(__file__).resolve().parent / "Data" / "raw"
DEFAULT_OUTPUT_DIR = Path(__file__).resolve().parent / "Data" / "processed"


@dataclass
class EmgDataset:
    path: Path
    data_by_channel: dict[int, np.ndarray]
    labels: dict[int, str]
    fs: float
    mat_variable: str

    @property
    def duration_seconds(self) -> float:
        first = next(iter(self.data_by_channel.values()))
        return len(first) / self.fs


def _natural_channel_number(label: object) -> int | None:
    match = re.search(r"EMG\s*(\d+)", str(label), flags=re.IGNORECASE)
    if not match:
        return None
    channel = int(match.group(1))
    return channel if 1 <= channel <= 8 else None


def load_emg_mat(path: str | Path) -> EmgDataset:
    mat_path = Path(path)
    mat = sio.loadmat(mat_path, squeeze_me=True, struct_as_record=False)
    variables = [key for key in mat if not key.startswith("__")]
    if not variables:
        raise ValueError(f"MAT file has no user variables: {mat_path}")

    root_name = variables[0]
    root = mat[root_name]
    analog_items = np.atleast_1d(getattr(root, "Analog", []))
    data_by_channel: dict[int, np.ndarray] = {}
    labels: dict[int, str] = {}
    fs_values: list[float] = []

    for item in analog_items:
        if not hasattr(item, "Labels") or not hasattr(item, "Data"):
            continue
        channel = _natural_channel_number(getattr(item, "Labels"))
        if channel is None:
            continue
        data = np.asarray(getattr(item, "Data"), dtype=float).reshape(-1)
        data = data[np.isfinite(data)]
        if data.size == 0:
            continue
        fs = float(getattr(item, "Frequency", np.nan))
        if math.isfinite(fs) and fs > 0:
            fs_values.append(fs)
        data_by_channel[channel] = data
        labels[channel] = str(getattr(item, "Labels"))

    if not data_by_channel:
        raise ValueError(f"No EMG 1-8 channels found in: {mat_path}")

    unique_fs = sorted(set(round(value, 6) for value in fs_values))
    if not unique_fs:
        raise ValueError(f"No valid EMG sampling frequency found in: {mat_path}")
    if len(unique_fs) > 1:
        raise ValueError(f"EMG channels have different sampling rates: {unique_fs}")

    return EmgDataset(
        path=mat_path,
        data_by_channel=dict(sorted(data_by_channel.items())),
        labels=labels,
        fs=float(unique_fs[0]),
        mat_variable=root_name,
    )


def moving_rms(rectified_signal: np.ndarray, window_samples: int) -> np.ndarray:
    squared = rectified_signal**2
    kernel = np.ones(window_samples, dtype=float) / window_samples
    return np.sqrt(np.convolve(squared, kernel, mode="same"))


def hampel_filter(data: np.ndarray, window_samples: int, threshold: float) -> tuple[np.ndarray, np.ndarray]:
    window = max(3, int(window_samples))
    if window % 2 == 0:
        window += 1
    series = pd.Series(np.asarray(data, dtype=float))
    rolling_median = series.rolling(window=window, center=True, min_periods=1).median()
    deviation = (series - rolling_median).abs()
    rolling_mad = deviation.rolling(window=window, center=True, min_periods=1).median()
    scale = 1.4826 * rolling_mad
    mask = (scale > 0) & (deviation > threshold * scale)
    filtered = series.copy()
    filtered[mask] = rolling_median[mask]
    return filtered.to_numpy(dtype=float), mask.to_numpy(dtype=bool)


def expand_mask(mask: np.ndarray, padding_samples: int) -> np.ndarray:
    if padding_samples <= 0 or not np.any(mask):
        return mask
    kernel = np.ones((padding_samples * 2) + 1, dtype=int)
    return np.convolve(mask.astype(int), kernel, mode="same") > 0


def interpolate_masked(data: np.ndarray, mask: np.ndarray) -> np.ndarray:
    values = np.asarray(data, dtype=float)
    if not np.any(mask):
        return values.copy()
    if np.all(mask):
        return np.full_like(values, np.nanmedian(values))
    idx = np.arange(values.size)
    cleaned = values.copy()
    cleaned[mask] = np.interp(idx[mask], idx[~mask], values[~mask])
    return cleaned


def artifact_clip_filter(data: np.ndarray, threshold: float, padding_samples: int) -> tuple[np.ndarray, np.ndarray]:
    values = np.asarray(data, dtype=float)
    median = np.nanmedian(values)
    mad = np.nanmedian(np.abs(values - median))
    scale = 1.4826 * mad
    if not np.isfinite(scale) or scale <= 0:
        return values.copy(), np.zeros_like(values, dtype=bool)
    mask = np.abs(values - median) > threshold * scale
    mask = expand_mask(mask, padding_samples)
    return interpolate_masked(values, mask), mask


def process_signal(
    raw: np.ndarray,
    fs: float,
    low_cut_hz: float,
    high_cut_hz: float,
    rms_window_ms: float,
    use_hampel: bool,
    hampel_window_ms: float,
    hampel_threshold: float,
    use_artifact_clip: bool,
    artifact_threshold: float,
    artifact_padding_ms: float,
) -> dict[str, np.ndarray]:
    if low_cut_hz <= 0 or high_cut_hz <= 0:
        raise ValueError("Filter cutoff must be positive.")
    if low_cut_hz >= high_cut_hz:
        raise ValueError("Low cutoff must be smaller than high cutoff.")
    nyquist = fs / 2.0
    if high_cut_hz >= nyquist:
        raise ValueError(f"High cutoff must be below Nyquist ({nyquist:.3f} Hz).")
    if hampel_window_ms <= 0:
        raise ValueError("Hampel window must be positive.")
    if hampel_threshold <= 0:
        raise ValueError("Hampel threshold must be positive.")
    if artifact_threshold <= 0:
        raise ValueError("Artifact threshold must be positive.")
    if artifact_padding_ms < 0:
        raise ValueError("Artifact padding must be zero or positive.")

    baseline_removed = signal.detrend(raw, type="linear")
    if use_hampel:
        hampel_window_samples = max(3, int(round((hampel_window_ms / 1000.0) * fs)))
        spike_removed, spike_mask = hampel_filter(baseline_removed, hampel_window_samples, hampel_threshold)
    else:
        spike_removed = baseline_removed.copy()
        hampel_mask = np.zeros_like(baseline_removed, dtype=bool)
    if use_hampel:
        hampel_mask = spike_mask

    if use_artifact_clip:
        artifact_padding_samples = int(round((artifact_padding_ms / 1000.0) * fs))
        artifact_removed, artifact_mask = artifact_clip_filter(spike_removed, artifact_threshold, artifact_padding_samples)
    else:
        artifact_removed = spike_removed.copy()
        artifact_mask = np.zeros_like(spike_removed, dtype=bool)

    spike_mask = hampel_mask | artifact_mask
    sos = signal.butter(4, [low_cut_hz, high_cut_hz], btype="bandpass", fs=fs, output="sos")
    filtered = signal.sosfiltfilt(sos, artifact_removed)
    rectified = np.abs(filtered)
    window_samples = max(1, int(round((rms_window_ms / 1000.0) * fs)))
    rms = moving_rms(rectified, window_samples)
    return {
        "baseline_removed": baseline_removed,
        "spike_removed": spike_removed,
        "artifact_removed": artifact_removed,
        "filtered": filtered,
        "rectified": rectified,
        "rms": rms,
        "_spike_mask": spike_mask,
        "_hampel_mask": hampel_mask,
        "_artifact_mask": artifact_mask,
    }


def safe_stem(path: Path) -> str:
    return re.sub(r"[^A-Za-z0-9가-힣_.-]+", "_", path.stem)


class IntervalSelector(Toplevel):
    def __init__(self, app: "EmgApp") -> None:
        super().__init__(app.root)
        self.app = app
        self.title("구간 설정")
        self.geometry("1050x720")
        self.start_var = DoubleVar(value=app.start_sec.get())
        self.end_var = DoubleVar(value=app.end_sec.get())
        self.channel_var = IntVar(value=app.first_selected_channel())
        self.span: SpanSelector | None = None

        top = ttk.Frame(self, padding=8)
        top.pack(fill="x")
        ttk.Label(top, text="표시 채널").pack(side="left")
        channels = [str(ch) for ch in app.loaded_dataset.data_by_channel]
        combo = ttk.Combobox(top, textvariable=self.channel_var, values=channels, width=8, state="readonly")
        combo.pack(side="left", padx=(6, 14))
        combo.bind("<<ComboboxSelected>>", lambda _event: self.redraw())

        ttk.Label(top, text="시작(s)").pack(side="left")
        ttk.Entry(top, textvariable=self.start_var, width=10).pack(side="left", padx=(6, 14))
        ttk.Label(top, text="끝(s)").pack(side="left")
        ttk.Entry(top, textvariable=self.end_var, width=10).pack(side="left", padx=(6, 14))
        ttk.Button(top, text="적용", command=self.apply).pack(side="right")

        self.duration_label = ttk.Label(top)
        self.duration_label.pack(side="right", padx=12)

        self.fig, self.ax = plt.subplots(figsize=(10, 5))
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        NavigationToolbar2Tk(self.canvas, self)
        self.redraw()

    def redraw(self) -> None:
        dataset = self.app.loaded_dataset
        channel = int(self.channel_var.get())
        y = dataset.data_by_channel[channel]
        t = np.arange(y.size) / dataset.fs
        self.ax.clear()
        self.ax.plot(t, y, linewidth=0.7)
        self.ax.set_title(f"{dataset.path.name} - EMG {channel}")
        self.ax.set_xlabel("Time (s)")
        self.ax.set_ylabel("Amplitude")
        self.ax.grid(True, alpha=0.3)
        self.ax.axvspan(self.start_var.get(), self.end_var.get(), color="tab:orange", alpha=0.25)
        self.span = SpanSelector(
            self.ax,
            self.on_select,
            "horizontal",
            useblit=True,
            props={"alpha": 0.25, "facecolor": "tab:orange"},
            interactive=True,
        )
        self.update_duration_label()
        self.canvas.draw_idle()

    def on_select(self, xmin: float, xmax: float) -> None:
        start, end = sorted((max(0.0, xmin), min(self.app.loaded_dataset.duration_seconds, xmax)))
        self.start_var.set(round(start, 4))
        self.end_var.set(round(end, 4))
        self.update_duration_label()
        self.redraw()

    def update_duration_label(self) -> None:
        duration = max(0.0, self.end_var.get() - self.start_var.get())
        self.duration_label.config(text=f"선택 구간: {duration:.3f} s")

    def apply(self) -> None:
        start = float(self.start_var.get())
        end = float(self.end_var.get())
        if start < 0 or end <= start or end > self.app.loaded_dataset.duration_seconds:
            messagebox.showerror("구간 오류", "시작/끝 시간을 데이터 길이 안에서 올바르게 설정하세요.")
            return
        self.app.start_sec.set(round(start, 4))
        self.app.end_sec.set(round(end, 4))
        self.app.update_duration()
        self.destroy()


class MvicIntervalSelector(Toplevel):
    def __init__(self, app: "EmgApp", channel: int, dataset: EmgDataset) -> None:
        super().__init__(app.root)
        self.app = app
        self.channel = channel
        self.dataset = dataset
        self.title(f"MVIC range - EMG {channel}")
        self.geometry("1050x720")
        duration = dataset.duration_seconds
        current_end = app.mvic_end_sec[channel].get()
        self.start_var = DoubleVar(value=app.mvic_start_sec[channel].get())
        self.end_var = DoubleVar(value=current_end if current_end > 0 else duration)
        self.span: SpanSelector | None = None

        top = ttk.Frame(self, padding=8)
        top.pack(fill="x")
        ttk.Label(top, text=f"EMG {channel}").pack(side="left")
        ttk.Label(top, text="Start (s)").pack(side="left", padx=(18, 6))
        ttk.Entry(top, textvariable=self.start_var, width=10).pack(side="left", padx=(0, 14))
        ttk.Label(top, text="End (s)").pack(side="left")
        ttk.Entry(top, textvariable=self.end_var, width=10).pack(side="left", padx=(6, 14))
        ttk.Button(top, text="Apply", command=self.apply).pack(side="right")
        self.duration_label = ttk.Label(top)
        self.duration_label.pack(side="right", padx=12)

        self.fig, self.ax = plt.subplots(figsize=(10, 5))
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        NavigationToolbar2Tk(self.canvas, self)
        self.redraw()

    def redraw(self) -> None:
        y = self.dataset.data_by_channel[self.channel]
        t = np.arange(y.size) / self.dataset.fs
        self.ax.clear()
        self.ax.plot(t, y, linewidth=0.7)
        self.ax.set_title(f"{self.dataset.path.name} - MVIC EMG {self.channel}")
        self.ax.set_xlabel("Time (s)")
        self.ax.set_ylabel("Amplitude")
        self.ax.grid(True, alpha=0.3)
        self.ax.axvspan(self.start_var.get(), self.end_var.get(), color="tab:orange", alpha=0.25)
        self.span = SpanSelector(
            self.ax,
            self.on_select,
            "horizontal",
            useblit=True,
            props={"alpha": 0.25, "facecolor": "tab:orange"},
            interactive=True,
        )
        self.update_duration_label()
        self.canvas.draw_idle()

    def on_select(self, xmin: float, xmax: float) -> None:
        start, end = sorted((max(0.0, xmin), min(self.dataset.duration_seconds, xmax)))
        self.start_var.set(round(start, 4))
        self.end_var.set(round(end, 4))
        self.update_duration_label()
        self.redraw()

    def update_duration_label(self) -> None:
        duration = max(0.0, self.end_var.get() - self.start_var.get())
        self.duration_label.config(text=f"Range: {duration:.3f} s")

    def apply(self) -> None:
        start = float(self.start_var.get())
        end = float(self.end_var.get())
        if start < 0 or end <= start or end > self.dataset.duration_seconds:
            messagebox.showerror("Range error", "Set start/end inside the MVIC data duration.")
            return
        self.app.mvic_start_sec[self.channel].set(round(start, 4))
        self.app.mvic_end_sec[self.channel].set(round(end, 4))
        self.app.update_mvic_interval_label(self.channel)
        self.destroy()


class EmgApp:
    def __init__(self, root: Tk) -> None:
        self.root = root
        self.root.title("EMG Processing GUI")
        self.root.geometry("980x720")
        self.loaded_dataset: EmgDataset | None = None
        self.trial_path = StringVar()
        self.output_path = StringVar(value=str(DEFAULT_OUTPUT_DIR))
        self.low_cut_hz = DoubleVar(value=10.0)
        self.high_cut_hz = DoubleVar(value=450.0)
        self.trial_rms_window_ms = DoubleVar(value=55.0)
        self.mvic_rms_window_ms = DoubleVar(value=55.0)
        self.use_hampel = BooleanVar(value=True)
        self.hampel_window_ms = DoubleVar(value=20.0)
        self.hampel_threshold = DoubleVar(value=4.0)
        self.use_artifact_clip = BooleanVar(value=True)
        self.artifact_threshold = DoubleVar(value=8.0)
        self.artifact_padding_ms = DoubleVar(value=5.0)
        self.start_sec = DoubleVar(value=0.0)
        self.end_sec = DoubleVar(value=0.0)
        self.duration_var = StringVar(value="0.000 s")
        self.channel_vars = {i: BooleanVar(value=True) for i in range(1, 9)}
        self.mvic_paths = {i: StringVar() for i in range(1, 9)}
        self.mvic_start_sec = {i: DoubleVar(value=0.0) for i in range(1, 9)}
        self.mvic_end_sec = {i: DoubleVar(value=0.0) for i in range(1, 9)}
        self.mvic_interval_labels = {i: StringVar(value="full") for i in range(1, 9)}
        self.status = StringVar(value="trial 파일을 선택하세요.")
        self._build()

    def _build(self) -> None:
        main = ttk.Frame(self.root, padding=12)
        main.pack(fill="both", expand=True)

        file_frame = ttk.LabelFrame(main, text="파일", padding=10)
        file_frame.pack(fill="x")
        ttk.Label(file_frame, text="Trial").grid(row=0, column=0, sticky="w")
        ttk.Entry(file_frame, textvariable=self.trial_path).grid(row=0, column=1, sticky="ew", padx=8)
        ttk.Button(file_frame, text="선택", command=self.select_trial).grid(row=0, column=2)
        ttk.Label(file_frame, text="Output").grid(row=1, column=0, sticky="w", pady=(8, 0))
        ttk.Entry(file_frame, textvariable=self.output_path).grid(row=1, column=1, sticky="ew", padx=8, pady=(8, 0))
        ttk.Button(file_frame, text="선택", command=self.select_output).grid(row=1, column=2, pady=(8, 0))
        settings_buttons = ttk.Frame(file_frame)
        settings_buttons.grid(row=2, column=1, sticky="w", padx=8, pady=(8, 0))
        ttk.Button(settings_buttons, text="Save settings", command=self.save_settings).pack(side="left")
        ttk.Button(settings_buttons, text="Load settings", command=self.load_settings).pack(side="left", padx=(8, 0))
        file_frame.columnconfigure(1, weight=1)

        body = ttk.Frame(main)
        body.pack(fill="both", expand=True, pady=10)

        channel_frame = ttk.LabelFrame(body, text="EMG 채널 / MVIC 파일", padding=10)
        channel_frame.pack(side="left", fill="both", expand=True)
        ttk.Button(channel_frame, text="전체 선택", command=lambda: self.set_all_channels(True)).grid(row=0, column=0, sticky="w")
        ttk.Button(channel_frame, text="전체 해제", command=lambda: self.set_all_channels(False)).grid(row=0, column=1, sticky="w", padx=6)
        ttk.Button(channel_frame, text="MVIC 전체 동일 파일", command=self.select_common_mvic).grid(row=0, column=2, sticky="w")

        for i in range(1, 9):
            ttk.Checkbutton(channel_frame, text=f"EMG {i}", variable=self.channel_vars[i]).grid(row=i, column=0, sticky="w", pady=3)
            ttk.Entry(channel_frame, textvariable=self.mvic_paths[i]).grid(row=i, column=1, columnspan=2, sticky="ew", padx=6, pady=3)
            ttk.Button(channel_frame, text="MVIC", command=lambda ch=i: self.select_mvic(ch)).grid(row=i, column=3, pady=3)
            ttk.Button(channel_frame, text="Range", command=lambda ch=i: self.open_mvic_interval_selector(ch)).grid(row=i, column=4, padx=(6, 0), pady=3)
            ttk.Label(channel_frame, textvariable=self.mvic_interval_labels[i], width=18).grid(row=i, column=5, sticky="w", padx=(6, 0), pady=3)
        channel_frame.columnconfigure(1, weight=1)
        channel_frame.columnconfigure(2, weight=1)

        settings = ttk.LabelFrame(body, text="처리 설정", padding=10)
        settings.pack(side="right", fill="y", padx=(10, 0))
        ttk.Label(settings, text="Bandpass low (Hz)").grid(row=0, column=0, sticky="w")
        ttk.Entry(settings, textvariable=self.low_cut_hz, width=12).grid(row=0, column=1, sticky="e")
        ttk.Label(settings, text="Bandpass high (Hz)").grid(row=1, column=0, sticky="w", pady=6)
        ttk.Entry(settings, textvariable=self.high_cut_hz, width=12).grid(row=1, column=1, sticky="e")
        ttk.Label(settings, text="Trial RMS window (ms)").grid(row=2, column=0, sticky="w")
        ttk.Entry(settings, textvariable=self.trial_rms_window_ms, width=12).grid(row=2, column=1, sticky="e")
        ttk.Label(settings, text="MVIC RMS window (ms)").grid(row=3, column=0, sticky="w", pady=6)
        ttk.Entry(settings, textvariable=self.mvic_rms_window_ms, width=12).grid(row=3, column=1, sticky="e")
        ttk.Checkbutton(settings, text="Hampel spike removal", variable=self.use_hampel).grid(row=4, column=0, columnspan=2, sticky="w", pady=(8, 0))
        ttk.Label(settings, text="Hampel window (ms)").grid(row=5, column=0, sticky="w", pady=6)
        ttk.Entry(settings, textvariable=self.hampel_window_ms, width=12).grid(row=5, column=1, sticky="e")
        ttk.Label(settings, text="Hampel threshold").grid(row=6, column=0, sticky="w")
        ttk.Entry(settings, textvariable=self.hampel_threshold, width=12).grid(row=6, column=1, sticky="e")
        ttk.Checkbutton(settings, text="Artifact interpolation", variable=self.use_artifact_clip).grid(row=7, column=0, columnspan=2, sticky="w", pady=(8, 0))
        ttk.Label(settings, text="Artifact threshold").grid(row=8, column=0, sticky="w", pady=6)
        ttk.Entry(settings, textvariable=self.artifact_threshold, width=12).grid(row=8, column=1, sticky="e")
        ttk.Label(settings, text="Artifact padding (ms)").grid(row=9, column=0, sticky="w")
        ttk.Entry(settings, textvariable=self.artifact_padding_ms, width=12).grid(row=9, column=1, sticky="e")

        ttk.Separator(settings).grid(row=10, column=0, columnspan=2, sticky="ew", pady=12)
        ttk.Label(settings, text="Start (s)").grid(row=11, column=0, sticky="w")
        ttk.Entry(settings, textvariable=self.start_sec, width=12).grid(row=11, column=1, sticky="e")
        ttk.Label(settings, text="End (s)").grid(row=12, column=0, sticky="w", pady=6)
        ttk.Entry(settings, textvariable=self.end_sec, width=12).grid(row=12, column=1, sticky="e")
        ttk.Label(settings, text="Duration").grid(row=13, column=0, sticky="w")
        ttk.Label(settings, textvariable=self.duration_var).grid(row=13, column=1, sticky="e")
        ttk.Button(settings, text="그래프에서 구간 설정", command=self.open_interval_selector).grid(
            row=14, column=0, columnspan=2, sticky="ew", pady=(12, 0)
        )

        ttk.Button(settings, text="처리 실행", command=self.process_async).grid(row=15, column=0, columnspan=2, sticky="ew", pady=(20, 0))
        ttk.Label(settings, textvariable=self.status, wraplength=260).grid(row=16, column=0, columnspan=2, sticky="ew", pady=(18, 0))

        self.log = ttk.Treeview(main, columns=("message",), show="headings", height=8)
        self.log.heading("message", text="Log")
        self.log.pack(fill="x")

    def log_message(self, message: str) -> None:
        self.log.insert("", END, values=(message,))
        children = self.log.get_children()
        self.log.see(children[-1])
        self.status.set(message)
        self.root.update_idletasks()

    def set_all_channels(self, value: bool) -> None:
        for var in self.channel_vars.values():
            var.set(value)

    def first_selected_channel(self) -> int:
        for channel, var in self.channel_vars.items():
            if var.get():
                return channel
        return 1

    def selected_channels(self) -> list[int]:
        return [channel for channel, var in self.channel_vars.items() if var.get()]

    def settings_payload(self) -> dict[str, object]:
        return {
            "version": 1,
            "output_path": self.output_path.get(),
            "processing": {
                "bandpass_low_hz": float(self.low_cut_hz.get()),
                "bandpass_high_hz": float(self.high_cut_hz.get()),
                "trial_rms_window_ms": float(self.trial_rms_window_ms.get()),
                "mvic_rms_window_ms": float(self.mvic_rms_window_ms.get()),
                "use_hampel": bool(self.use_hampel.get()),
                "hampel_window_ms": float(self.hampel_window_ms.get()),
                "hampel_threshold": float(self.hampel_threshold.get()),
                "use_artifact_clip": bool(self.use_artifact_clip.get()),
                "artifact_threshold": float(self.artifact_threshold.get()),
                "artifact_padding_ms": float(self.artifact_padding_ms.get()),
            },
            "channels": {
                str(channel): {
                    "enabled": bool(self.channel_vars[channel].get()),
                    "mvic_path": self.mvic_paths[channel].get(),
                    "mvic_start_sec": float(self.mvic_start_sec[channel].get()),
                    "mvic_end_sec": float(self.mvic_end_sec[channel].get()),
                }
                for channel in range(1, 9)
            },
        }

    def save_settings(self) -> None:
        path = filedialog.asksaveasfilename(
            initialdir=str(Path(__file__).resolve().parent),
            defaultextension=".json",
            filetypes=[("JSON settings", "*.json"), ("All files", "*.*")],
            title="Save EMG settings",
        )
        if not path:
            return
        try:
            Path(path).write_text(json.dumps(self.settings_payload(), indent=2, ensure_ascii=False), encoding="utf-8")
        except Exception as exc:
            messagebox.showerror("Save settings failed", str(exc))
            return
        self.log_message(f"Saved settings: {path}")

    def load_settings(self) -> None:
        path = filedialog.askopenfilename(
            initialdir=str(Path(__file__).resolve().parent),
            filetypes=[("JSON settings", "*.json"), ("All files", "*.*")],
            title="Load EMG settings",
        )
        if not path:
            return
        try:
            payload = json.loads(Path(path).read_text(encoding="utf-8"))
            processing = payload.get("processing", {})
            self.output_path.set(str(payload.get("output_path", self.output_path.get())))
            self.low_cut_hz.set(float(processing.get("bandpass_low_hz", self.low_cut_hz.get())))
            self.high_cut_hz.set(float(processing.get("bandpass_high_hz", self.high_cut_hz.get())))
            self.trial_rms_window_ms.set(float(processing.get("trial_rms_window_ms", self.trial_rms_window_ms.get())))
            self.mvic_rms_window_ms.set(float(processing.get("mvic_rms_window_ms", self.mvic_rms_window_ms.get())))
            self.use_hampel.set(bool(processing.get("use_hampel", self.use_hampel.get())))
            self.hampel_window_ms.set(float(processing.get("hampel_window_ms", self.hampel_window_ms.get())))
            self.hampel_threshold.set(float(processing.get("hampel_threshold", self.hampel_threshold.get())))
            self.use_artifact_clip.set(bool(processing.get("use_artifact_clip", self.use_artifact_clip.get())))
            self.artifact_threshold.set(float(processing.get("artifact_threshold", self.artifact_threshold.get())))
            self.artifact_padding_ms.set(float(processing.get("artifact_padding_ms", self.artifact_padding_ms.get())))

            channels = payload.get("channels", {})
            for channel in range(1, 9):
                values = channels.get(str(channel), {})
                self.channel_vars[channel].set(bool(values.get("enabled", self.channel_vars[channel].get())))
                self.mvic_paths[channel].set(str(values.get("mvic_path", "")))
                self.mvic_start_sec[channel].set(float(values.get("mvic_start_sec", 0.0) or 0.0))
                self.mvic_end_sec[channel].set(float(values.get("mvic_end_sec", 0.0) or 0.0))
                self.update_mvic_interval_label(channel)
        except Exception as exc:
            messagebox.showerror("Load settings failed", str(exc))
            return
        self.log_message(f"Loaded settings: {path}")

    def select_trial(self) -> None:
        path = filedialog.askopenfilename(
            initialdir=str(RAW_DIR if RAW_DIR.exists() else Path.cwd()),
            filetypes=[("MAT files", "*.mat"), ("All files", "*.*")],
            title="Trial MAT 파일 선택",
        )
        if not path:
            return
        try:
            dataset = load_emg_mat(path)
        except Exception as exc:
            messagebox.showerror("파일 로딩 실패", str(exc))
            return
        self.loaded_dataset = dataset
        self.trial_path.set(str(dataset.path))
        self.start_sec.set(0.0)
        self.end_sec.set(round(dataset.duration_seconds, 4))
        for channel in self.channel_vars:
            self.channel_vars[channel].set(self.channel_vars[channel].get() and channel in dataset.data_by_channel)
        self.update_duration()
        self.log_message(f"Loaded {dataset.path.name}: fs={dataset.fs:.3f} Hz, duration={dataset.duration_seconds:.3f} s")

    def select_output(self) -> None:
        path = filedialog.askdirectory(initialdir=str(DEFAULT_OUTPUT_DIR.parent), title="Output 폴더 선택")
        if path:
            self.output_path.set(path)

    def select_mvic(self, channel: int) -> None:
        path = filedialog.askopenfilename(
            initialdir=str(RAW_DIR if RAW_DIR.exists() else Path.cwd()),
            filetypes=[("MAT files", "*.mat"), ("All files", "*.*")],
            title=f"EMG {channel} MVIC 파일 선택",
        )
        if path:
            self.mvic_paths[channel].set(path)
            self.reset_mvic_interval(channel)

    def select_common_mvic(self) -> None:
        path = filedialog.askopenfilename(
            initialdir=str(RAW_DIR if RAW_DIR.exists() else Path.cwd()),
            filetypes=[("MAT files", "*.mat"), ("All files", "*.*")],
            title="공통 MVIC 파일 선택",
        )
        if path:
            for channel in self.selected_channels():
                self.mvic_paths[channel].set(path)
                self.reset_mvic_interval(channel)

    def update_duration(self) -> None:
        duration = max(0.0, float(self.end_sec.get()) - float(self.start_sec.get()))
        self.duration_var.set(f"{duration:.3f} s")

    def reset_mvic_interval(self, channel: int) -> None:
        self.mvic_start_sec[channel].set(0.0)
        self.mvic_end_sec[channel].set(0.0)
        self.mvic_interval_labels[channel].set("full")

    def update_mvic_interval_label(self, channel: int) -> None:
        start = self.mvic_start_sec[channel].get()
        end = self.mvic_end_sec[channel].get()
        if end > start:
            self.mvic_interval_labels[channel].set(f"{start:.3f}-{end:.3f}s")
        else:
            self.mvic_interval_labels[channel].set("full")

    def open_mvic_interval_selector(self, channel: int) -> None:
        path_text = self.mvic_paths[channel].get().strip()
        if not path_text:
            messagebox.showwarning("MVIC needed", f"Select an MVIC file for EMG {channel} first.")
            return
        try:
            dataset = load_emg_mat(path_text)
        except Exception as exc:
            messagebox.showerror("MVIC load failed", str(exc))
            return
        if channel not in dataset.data_by_channel:
            messagebox.showerror("MVIC channel missing", f"EMG {channel} was not found in this MVIC file.")
            return
        if self.mvic_end_sec[channel].get() <= self.mvic_start_sec[channel].get():
            self.mvic_start_sec[channel].set(0.0)
            self.mvic_end_sec[channel].set(round(dataset.duration_seconds, 4))
            self.update_mvic_interval_label(channel)
        MvicIntervalSelector(self, channel, dataset)

    def open_interval_selector(self) -> None:
        if self.loaded_dataset is None:
            messagebox.showwarning("Trial 필요", "먼저 trial 파일을 선택하세요.")
            return
        IntervalSelector(self)

    def process_async(self) -> None:
        thread = threading.Thread(target=self.process, daemon=True)
        thread.start()

    def process(self) -> None:
        try:
            self._process()
        except Exception as exc:
            error_message = str(exc)
            self.root.after(0, lambda: messagebox.showerror("처리 실패", error_message))
            self.root.after(0, lambda: self.log_message(f"Error: {error_message}"))

    def _process(self) -> None:
        if self.loaded_dataset is None:
            raise ValueError("Trial file is not loaded.")
        channels = self.selected_channels()
        if not channels:
            raise ValueError("Select at least one EMG channel.")

        dataset = self.loaded_dataset
        start = float(self.start_sec.get())
        end = float(self.end_sec.get())
        if end <= start:
            raise ValueError("End time must be after start time.")
        start_idx = max(0, int(round(start * dataset.fs)))
        end_idx = min(len(next(iter(dataset.data_by_channel.values()))), int(round(end * dataset.fs)))
        if end_idx <= start_idx:
            raise ValueError("Selected interval has no samples.")

        output_root = Path(self.output_path.get())
        run_dir = output_root / f"{safe_stem(dataset.path)}_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
        run_dir.mkdir(parents=True, exist_ok=True)

        low = float(self.low_cut_hz.get())
        high = float(self.high_cut_hz.get())
        trial_rms_ms = float(self.trial_rms_window_ms.get())
        mvic_rms_ms = float(self.mvic_rms_window_ms.get())
        use_hampel = bool(self.use_hampel.get())
        hampel_window_ms = float(self.hampel_window_ms.get())
        hampel_threshold = float(self.hampel_threshold.get())
        use_artifact_clip = bool(self.use_artifact_clip.get())
        artifact_threshold = float(self.artifact_threshold.get())
        artifact_padding_ms = float(self.artifact_padding_ms.get())
        time = np.arange(end_idx - start_idx) / dataset.fs
        report_lines = [
            "EMG processing report",
            f"Created: {datetime.now().isoformat(timespec='seconds')}",
            f"Trial file: {dataset.path}",
            f"MAT variable: {dataset.mat_variable}",
            f"Trial sampling frequency: {dataset.fs:.6f} Hz",
            f"Selected interval: {start:.6f} - {end:.6f} s ({end - start:.6f} s)",
            f"Samples: {start_idx} - {end_idx}",
            "Pipeline: baseline removal (linear detrend) -> Hampel spike removal -> 4th-order Butterworth bandpass -> full-wave rectification -> moving RMS",
            f"Bandpass: {low:g} - {high:g} Hz",
            f"Trial RMS window: {trial_rms_ms:g} ms ({max(1, int(round((trial_rms_ms / 1000.0) * dataset.fs)))} samples)",
            f"MVIC RMS window: {mvic_rms_ms:g} ms",
            f"Hampel spike removal: {'on' if use_hampel else 'off'}",
            f"Hampel window: {hampel_window_ms:g} ms",
            f"Hampel threshold: {hampel_threshold:g} MAD",
            f"Artifact interpolation: {'on' if use_artifact_clip else 'off'}",
            f"Artifact threshold: {artifact_threshold:g} MAD",
            f"Artifact padding: {artifact_padding_ms:g} ms",
            "",
        ]

        mvic_cache: dict[Path, EmgDataset] = {}
        mvic_records: list[dict[str, object]] = []
        for channel in channels:
            self.root.after(0, lambda ch=channel: self.log_message(f"Processing EMG {ch}"))
            raw = dataset.data_by_channel[channel][start_idx:end_idx]
            processed = process_signal(
                raw,
                dataset.fs,
                low,
                high,
                trial_rms_ms,
                use_hampel,
                hampel_window_ms,
                hampel_threshold,
                use_artifact_clip,
                artifact_threshold,
                artifact_padding_ms,
            )
            trial_spike_count = int(np.sum(processed["_spike_mask"]))
            trial_artifact_count = int(np.sum(processed["_artifact_mask"]))
            channel_dir = run_dir / f"EMG_{channel}"
            channel_dir.mkdir(parents=True, exist_ok=True)

            mvic_value = None
            mvic_fs = None
            mvic_window_samples = None
            mvic_start = None
            mvic_end = None
            mvic_start_idx = None
            mvic_end_idx = None
            mvic_spike_count = None
            mvic_artifact_count = None
            mvic_path_text = self.mvic_paths[channel].get().strip()
            if mvic_path_text:
                mvic_path = Path(mvic_path_text)
                if mvic_path not in mvic_cache:
                    mvic_cache[mvic_path] = load_emg_mat(mvic_path)
                mvic_dataset = mvic_cache[mvic_path]
                if channel not in mvic_dataset.data_by_channel:
                    raise ValueError(f"EMG {channel} not found in MVIC file: {mvic_path}")
                mvic_fs = mvic_dataset.fs
                mvic_signal = mvic_dataset.data_by_channel[channel]
                mvic_start = float(self.mvic_start_sec[channel].get())
                mvic_end = float(self.mvic_end_sec[channel].get())
                if mvic_end <= mvic_start:
                    mvic_start = 0.0
                    mvic_end = len(mvic_signal) / mvic_dataset.fs
                if mvic_start < 0 or mvic_end <= mvic_start or mvic_end > len(mvic_signal) / mvic_dataset.fs:
                    raise ValueError(f"Invalid MVIC range for EMG {channel}.")
                mvic_start_idx = max(0, int(round(mvic_start * mvic_dataset.fs)))
                mvic_end_idx = min(len(mvic_signal), int(round(mvic_end * mvic_dataset.fs)))
                mvic_window_samples = max(1, int(round((mvic_rms_ms / 1000.0) * mvic_dataset.fs)))
                mvic_processed = process_signal(
                    mvic_signal[mvic_start_idx:mvic_end_idx],
                    mvic_dataset.fs,
                    low,
                    high,
                    mvic_rms_ms,
                    use_hampel,
                    hampel_window_ms,
                    hampel_threshold,
                    use_artifact_clip,
                    artifact_threshold,
                    artifact_padding_ms,
                )
                mvic_spike_count = int(np.sum(mvic_processed["_spike_mask"]))
                mvic_artifact_count = int(np.sum(mvic_processed["_artifact_mask"]))
                mvic_value = float(np.nanmean(mvic_processed["rms"]))
                if mvic_value > 0:
                    processed["normalized_rms"] = processed["rms"] / mvic_value

            self.write_channel_outputs(channel_dir, channel, time, processed, mvic_value, mvic_fs, trial_spike_count, trial_artifact_count)
            mvic_records.append(
                {
                    "channel": channel,
                    "trial_label": dataset.labels.get(channel, f"EMG {channel}"),
                    "mvic_file": mvic_path_text or "not selected",
                    "mvic_sampling_frequency_hz": mvic_fs,
                    "mvic_start_s": mvic_start,
                    "mvic_end_s": mvic_end,
                    "mvic_start_sample": mvic_start_idx,
                    "mvic_end_sample": mvic_end_idx,
                    "mvic_bandpass_low_hz": low if mvic_value is not None else None,
                    "mvic_bandpass_high_hz": high if mvic_value is not None else None,
                    "mvic_rms_window_ms": mvic_rms_ms if mvic_value is not None else None,
                    "mvic_rms_window_samples": mvic_window_samples,
                    "mvic_hampel_spike_count": mvic_spike_count,
                    "mvic_artifact_interpolated_count": mvic_artifact_count,
                    "mvic_result_voltage_mean_rms": mvic_value,
                }
            )
            report_lines.append(f"EMG {channel}:")
            report_lines.append(f"  Label: {dataset.labels.get(channel, f'EMG {channel}')}")
            report_lines.append(f"  Output folder: {channel_dir}")
            report_lines.append(f"  MVIC file: {mvic_path_text or 'not selected'}")
            report_lines.append(f"  MVIC sampling frequency: {mvic_fs if mvic_fs is not None else 'not calculated'} Hz")
            report_lines.append(
                f"  MVIC selected interval: {mvic_start:.6f} - {mvic_end:.6f} s"
                if mvic_value is not None
                else "  MVIC selected interval: not calculated"
            )
            if mvic_value is not None:
                report_lines.append(f"  MVIC bandpass: {low:g} - {high:g} Hz")
            else:
                report_lines.append("  MVIC bandpass: not calculated")
            report_lines.append(f"  Trial Hampel spikes replaced: {trial_spike_count}")
            report_lines.append(f"  MVIC Hampel spikes replaced: {mvic_spike_count if mvic_spike_count is not None else 'not calculated'}")
            report_lines.append(f"  Trial artifact samples interpolated: {trial_artifact_count}")
            report_lines.append(f"  MVIC artifact samples interpolated: {mvic_artifact_count if mvic_artifact_count is not None else 'not calculated'}")
            report_lines.append(f"  MVIC result voltage (mean RMS): {mvic_value if mvic_value is not None else 'not calculated'}")
            report_lines.append("")

        pd.DataFrame(mvic_records).to_excel(run_dir / "MVIC_result_voltage.xlsx", index=False)
        (run_dir / "processing_report.txt").write_text("\n".join(report_lines), encoding="utf-8")
        self.root.after(0, lambda: self.log_message(f"Done: {run_dir}"))
        self.root.after(0, lambda: messagebox.showinfo("완료", f"처리 완료\n{run_dir}"))

    def write_channel_outputs(
        self,
        channel_dir: Path,
        channel: int,
        time: np.ndarray,
        processed: dict[str, np.ndarray],
        mvic_value: float | None,
        mvic_fs: float | None,
        trial_spike_count: int,
        trial_artifact_count: int,
    ) -> None:
        for name, values in processed.items():
            if name.startswith("_"):
                continue
            df = pd.DataFrame({"time_s": time, f"EMG_{channel}_{name}": values})
            df.to_excel(channel_dir / f"{name}.xlsx", index=False)
            fig, ax = plt.subplots(figsize=(10, 4))
            ax.plot(time, values, linewidth=0.8)
            ax.set_title(f"EMG {channel} - {name}")
            ax.set_xlabel("Time (s)")
            ax.set_ylabel("Amplitude")
            ax.grid(True, alpha=0.3)
            fig.tight_layout()
            fig.savefig(channel_dir / f"{name}.png", dpi=150)
            plt.close(fig)

        summary = {
            "channel": channel,
            "mvic_sampling_frequency_hz": mvic_fs,
            "mvic_result_voltage_mean_rms": mvic_value,
            "trial_hampel_spikes_replaced": trial_spike_count,
            "trial_artifact_samples_interpolated": trial_artifact_count,
            "rms_mean": float(np.nanmean(processed["rms"])),
            "rms_max": float(np.nanmax(processed["rms"])),
        }
        pd.DataFrame([summary]).to_excel(channel_dir / "summary.xlsx", index=False)


def main() -> None:
    root = Tk()
    EmgApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
