from __future__ import annotations

import argparse
import sys
import webbrowser
from pathlib import Path
from typing import Any

from .validation import SUMMARY_COLUMNS
from .io import QUERY_FORMATS, REFERENCE_FORMATS
from .batch import discover_read_inputs, run_desktop_batch, scan_plasmid_library
from .diagnostics import collect_install_diagnostics, format_install_diagnostics


try:  # pragma: no cover - exercised only when PySide6 is installed locally.
    from PySide6.QtCore import Qt, QThread, QUrl, Signal
    from PySide6.QtGui import QColor, QDesktopServices
    from PySide6.QtWidgets import (
        QApplication,
        QCheckBox,
        QFileDialog,
        QGridLayout,
        QGroupBox,
        QHBoxLayout,
        QLabel,
        QLineEdit,
        QMainWindow,
        QMessageBox,
        QPlainTextEdit,
        QProgressBar,
        QPushButton,
        QSpinBox,
        QTableWidget,
        QTableWidgetItem,
        QVBoxLayout,
        QWidget,
    )

    PYSIDE6_IMPORT_ERROR: ImportError | None = None
except ImportError as exc:  # pragma: no cover - local environment dependent.
    PYSIDE6_IMPORT_ERROR = exc


RESULT_COLUMNS = [
    ("read_file", "Read"), ("selected_plasmid", "Plasmid"), ("qc_status", "Status"),
    ("identity", "Identity"), ("orientation", "Direction"), ("main_warning_messages", "Notes"),
]

STATUS_COLORS = {
    "PASS": "#e8f5e9",
    "PASS_WITH_NOTES": "#fff8d6",
    "WARNING": "#fff1df",
    "FAIL": "#ffe5e5",
    "ERROR": "#f1f3f4",
}


def missing_pyside6_message() -> str:
    return (
        "PySide6 is required for the desktop GUI. Install it with: "
        "python -m pip install -r requirements-gui.txt "
        "or, from the workspace root: python -m pip install -r plasmid_qc\\requirements-gui.txt"
    )


def require_pyside6() -> None:
    if PYSIDE6_IMPORT_ERROR is not None:
        raise RuntimeError(missing_pyside6_message()) from PYSIDE6_IMPORT_ERROR


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Launch the local plasmid QC desktop app.")
    parser.add_argument("--check-install", action="store_true", help="Print dependency diagnostics and exit.")
    return parser


if PYSIDE6_IMPORT_ERROR is None:  # pragma: no branch

    class BatchWorker(QThread):
        progress = Signal(str, int, int)
        completed = Signal(object)
        failed = Signal(str)

        def __init__(
            self,
            library_dir: Path,
            read_paths: list[Path],
            out_dir: Path,
            min_quality: int,
            circular: bool,
            generate_html: bool,
            generate_json: bool,
            use_blast: bool,
        ) -> None:
            super().__init__()
            self.library_dir = library_dir
            self.read_paths = read_paths
            self.out_dir = out_dir
            self.min_quality = min_quality
            self.circular = circular
            self.generate_html = generate_html
            self.generate_json = generate_json
            self.use_blast = use_blast

        def run(self) -> None:
            try:
                result = run_desktop_batch(
                    library_dir=self.library_dir,
                    read_paths=self.read_paths,
                    out_dir=self.out_dir,
                    min_quality=self.min_quality,
                    circular=self.circular,
                    generate_html=self.generate_html,
                    generate_json=self.generate_json,
                    use_blast=self.use_blast,
                    progress_callback=self.progress.emit,
                    cancelled=self.isInterruptionRequested,
                )
            except Exception as exc:
                self.failed.emit(str(exc))
                return
            self.completed.emit(result)


    class MainWindow(QMainWindow):
        def __init__(self) -> None:
            super().__init__()
            self.setWindowTitle("PlasmidMap · Read review")
            self.resize(1280, 820)
            self.read_paths: list[Path] = []
            self.batch_result: Any | None = None
            self.worker: BatchWorker | None = None
            self.diagnostics = collect_install_diagnostics()
            self._build_ui()

        def _build_ui(self) -> None:
            root = QWidget()
            layout = QVBoxLayout(root)
            columns = QHBoxLayout()
            setup, review = QVBoxLayout(), QVBoxLayout()
            setup.addWidget(self._library_group())
            setup.addWidget(self._reads_group())
            setup.addWidget(self._settings_group())
            setup.addStretch()
            review.addLayout(self._run_controls())
            review.addWidget(self._results_group(), stretch=2)
            self.detail = QPlainTextEdit()
            self.detail.setReadOnly(True)
            self.detail.setPlaceholderText("Select a result to inspect measurements, warnings and report paths.")
            review.addWidget(self.detail,stretch=1)
            review.addLayout(self._action_buttons())
            columns.addLayout(setup, 2)
            columns.addLayout(review, 3)
            layout.addLayout(columns)
            self.results_table.itemSelectionChanged.connect(self.show_detail)
            self.setStyleSheet("QGroupBox {font-weight:600;margin-top:9px;padding-top:8px} QPushButton {padding:6px} QTableWidget {alternate-background-color:#f2f7fa}")
            self.setCentralWidget(root)

        def _library_group(self) -> QGroupBox:
            group = QGroupBox("Reference plasmid library")
            layout = QGridLayout(group)
            self.library_path_edit = QLineEdit()
            self.library_path_edit.setReadOnly(True)
            choose = QPushButton("Choose plasmid library folder")
            choose.clicked.connect(self.choose_library_folder)
            self.library_status = QLabel("No library selected.")
            self.skipped_files = QPlainTextEdit()
            self.skipped_files.setReadOnly(True)
            self.skipped_files.setMaximumHeight(70)
            layout.addWidget(self.library_path_edit, 0, 0)
            layout.addWidget(choose, 0, 1)
            single = QPushButton("Choose one reference")
            single.clicked.connect(self.choose_reference_file)
            layout.addWidget(single, 0, 2)
            layout.addWidget(self.library_status, 1, 0, 1, 2)
            layout.addWidget(self.skipped_files, 2, 0, 1, 2)
            return group

        def _reads_group(self) -> QGroupBox:
            group = QGroupBox("Sequencing reads")
            layout = QVBoxLayout(group)
            buttons = QHBoxLayout()
            add_files = QPushButton("Add sequencing files")
            add_folder = QPushButton("Add reads folder")
            clear = QPushButton("Clear reads")
            add_files.clicked.connect(self.add_read_files)
            add_folder.clicked.connect(self.add_reads_folder)
            clear.clicked.connect(self.clear_reads)
            buttons.addWidget(add_files)
            buttons.addWidget(add_folder)
            buttons.addWidget(clear)
            buttons.addStretch()
            self.reads_table = QTableWidget(0, 1)
            self.reads_table.setHorizontalHeaderLabels(["selected read files"])
            self.reads_table.horizontalHeader().setStretchLastSection(True)
            self.reads_table.setMinimumHeight(120)
            layout.addLayout(buttons)
            layout.addWidget(QLabel("Accepted: "+", ".join(QUERY_FORMATS)))
            layout.addWidget(self.reads_table)
            return group

        def _settings_group(self) -> QGroupBox:
            group = QGroupBox("Run settings")
            layout = QGridLayout(group)
            self.output_path_edit = QLineEdit()
            self.output_path_edit.setReadOnly(True)
            choose_output = QPushButton("Choose output folder")
            choose_output.clicked.connect(self.choose_output_folder)
            self.min_quality = QSpinBox()
            self.min_quality.setRange(0, 60)
            self.min_quality.setValue(20)
            self.circular = QCheckBox("Treat plasmids as circular")
            self.circular.setChecked(True)
            self.generate_html = QCheckBox("Generate HTML reports")
            self.generate_html.setChecked(True)
            self.generate_json = QCheckBox("Generate JSON reports")
            self.generate_json.setChecked(True)
            self.open_summary = QCheckBox("Open summary report after run")
            self.open_summary.setChecked(True)
            
            env_check = QPushButton("Environment check")
            env_check.clicked.connect(self.show_environment_check)
            layout.addWidget(QLabel("Output folder"), 0, 0)
            layout.addWidget(self.output_path_edit, 0, 1)
            layout.addWidget(choose_output, 0, 2)
            layout.addWidget(QLabel("Minimum Phred quality"), 1, 0)
            layout.addWidget(self.min_quality, 1, 1)
            layout.addWidget(env_check, 1, 2)
            layout.addWidget(self.circular, 2, 0)
            layout.addWidget(self.generate_html, 2, 1)
            layout.addWidget(self.generate_json, 2, 2)
            layout.addWidget(self.open_summary, 3, 0)
            return group

        def _run_controls(self) -> QHBoxLayout:
            layout = QHBoxLayout()
            self.run_button = QPushButton("Run local alignment")
            self.run_button.clicked.connect(self.run_batch)
            self.cancel_button = QPushButton("Cancel")
            self.cancel_button.setEnabled(False)
            self.cancel_button.clicked.connect(lambda: self.worker.requestInterruption() if self.worker else None)
            self.progress = QProgressBar()
            self.status = QLabel("Local alignment only")
            layout.addWidget(self.run_button)
            layout.addWidget(self.cancel_button)
            layout.addWidget(self.progress, stretch=1)
            layout.addWidget(self.status)
            return layout

        def _results_group(self) -> QGroupBox:
            group = QGroupBox("Results")
            layout = QVBoxLayout(group)
            self.results_table = QTableWidget(0, len(RESULT_COLUMNS))
            self.results_table.setHorizontalHeaderLabels([label for _, label in RESULT_COLUMNS])
            self.results_table.horizontalHeader().setStretchLastSection(True)
            self.results_table.setSelectionBehavior(QTableWidget.SelectRows)
            self.results_table.setSelectionMode(QTableWidget.SingleSelection)
            layout.addWidget(self.results_table)
            return group

        def _action_buttons(self) -> QHBoxLayout:
            layout = QHBoxLayout()
            open_html = QPushButton("Open HTML report")
            open_json = QPushButton("Open JSON report")
            open_folder = QPushButton("Open output folder")
            copy_row = QPushButton("Copy summary row")
            open_html.clicked.connect(self.open_selected_html)
            open_json.clicked.connect(self.open_selected_json)
            open_folder.clicked.connect(self.open_output_folder)
            copy_row.clicked.connect(self.copy_selected_row)
            layout.addWidget(open_html)
            layout.addWidget(open_json)
            layout.addWidget(open_folder)
            layout.addWidget(copy_row)
            layout.addStretch()
            return layout

        def show_detail(self):
            items = self.results_table.selectedItems()
            row = items[0].data(Qt.UserRole) if items else {}
            self.detail.setPlainText("\n".join(f"{k.replace('_',' ').title()}: {v}" for k,v in (row or {}).items() if v))

        def choose_reference_file(self) -> None:
            pattern = " ".join("*" + ext for ext in sorted(REFERENCE_FORMATS))
            path, _ = QFileDialog.getOpenFileName(self, "Choose one reference", "", f"Reference files ({pattern})")
            if path:
                self.library_path_edit.setText(path)
                self.library_status.setText("One reference selected.")
                self.skipped_files.clear()

        def choose_library_folder(self) -> None:
            folder = QFileDialog.getExistingDirectory(self, "Choose plasmid library folder")
            if not folder:
                return
            self.library_path_edit.setText(folder)
            scan = scan_plasmid_library(folder)
            types = ", ".join(scan.supported_extensions) if scan.supported_extensions else "none"
            self.library_status.setText(f"{scan.file_count} plasmid files found. Supported file types: {types}.")
            if scan.skipped_files:
                self.skipped_files.setPlainText(
                    "\n".join(f"{item.path.name}: {item.reason}" for item in scan.skipped_files[:50])
                )
            else:
                self.skipped_files.setPlainText("No skipped files.")

        def add_read_files(self) -> None:
            files, _ = QFileDialog.getOpenFileNames(
                self,
                "Add sequencing files",
                "",
                "Sequencing reads ("+" ".join("*"+ext for ext in QUERY_FORMATS)+");;All files (*)",
            )
            self._add_reads([Path(path) for path in files])

        def add_reads_folder(self) -> None:
            folder = QFileDialog.getExistingDirectory(self, "Choose reads folder")
            if not folder:
                return
            self._add_reads(discover_read_inputs(folders=[folder]))

        def clear_reads(self) -> None:
            self.read_paths = []
            self._refresh_reads_table()

        def choose_output_folder(self) -> None:
            folder = QFileDialog.getExistingDirectory(self, "Choose output folder")
            if folder:
                self.output_path_edit.setText(folder)

        def show_environment_check(self) -> None:
            QMessageBox.information(self, "Environment check", format_install_diagnostics(collect_install_diagnostics()))

        def run_batch(self) -> None:
            if not self.library_path_edit.text():
                QMessageBox.warning(self, "Missing plasmid library", "Choose a reference file or plasmid library folder first.")
                return
            if not self.read_paths:
                QMessageBox.warning(self, "Missing reads", "Add one or more sequencing read files first.")
                return
            if not self.output_path_edit.text():
                QMessageBox.warning(self, "Missing output folder", "Choose an output folder first.")
                return
            self.run_button.setEnabled(False)
            self.cancel_button.setEnabled(True)
            self.progress.setValue(0)
            self.status.setText("Starting.")
            self.worker = BatchWorker(
                library_dir=Path(self.library_path_edit.text()),
                read_paths=self.read_paths,
                out_dir=Path(self.output_path_edit.text()),
                min_quality=self.min_quality.value(),
                circular=self.circular.isChecked(),
                generate_html=self.generate_html.isChecked(),
                generate_json=self.generate_json.isChecked(),
                use_blast=False,
            )
            self.worker.progress.connect(self.on_progress)
            self.worker.completed.connect(self.on_completed)
            self.worker.failed.connect(self.on_failed)
            self.worker.start()

        def on_progress(self, message: str, current: int, total: int) -> None:
            self.status.setText(message)
            self.progress.setMaximum(max(total, 1))
            self.progress.setValue(current)

        def on_completed(self, result: Any) -> None:
            self.batch_result = result
            self.run_button.setEnabled(True)
            self.cancel_button.setEnabled(False)
            self.progress.setValue(self.progress.maximum())
            self.status.setText(f"{len(result.rows)} reads processed. Summary: {result.summary_path}")
            self._populate_results(result.rows)
            if self.open_summary.isChecked():
                self._open_path(result.index_path)

        def on_failed(self, message: str) -> None:
            self.run_button.setEnabled(True)
            self.cancel_button.setEnabled(False)
            self.status.setText("Failed.")
            QMessageBox.critical(self, "Batch failed", message)

        def open_selected_html(self) -> None:
            row = self._selected_result_row()
            if row:
                self._open_report_path(row.get("html_report_path", ""))

        def open_selected_json(self) -> None:
            row = self._selected_result_row()
            if row:
                self._open_report_path(row.get("json_report_path", ""))

        def open_output_folder(self) -> None:
            output = self.output_path_edit.text()
            if output:
                QDesktopServices.openUrl(QUrl.fromLocalFile(output))

        def copy_selected_row(self) -> None:
            row = self._selected_result_row()
            if not row:
                return
            QApplication.clipboard().setText("\t".join(row.get(key, "") for key in SUMMARY_COLUMNS))

        def _add_reads(self, paths: list[Path]) -> None:
            current = {path.resolve() for path in self.read_paths if path.exists()}
            for path in paths:
                if path.is_file() and path.suffix.lower() in QUERY_FORMATS:
                    resolved = path.resolve()
                    if resolved not in current:
                        self.read_paths.append(path)
                        current.add(resolved)
            self.read_paths.sort(key=lambda path: str(path).lower())
            self._refresh_reads_table()

        def _refresh_reads_table(self) -> None:
            self.reads_table.setRowCount(len(self.read_paths))
            for row_index, path in enumerate(self.read_paths):
                self.reads_table.setItem(row_index, 0, QTableWidgetItem(str(path)))

        def _populate_results(self, rows: list[dict[str, str]]) -> None:
            self.results_table.setRowCount(len(rows))
            for row_index, row in enumerate(rows):
                color = QColor(STATUS_COLORS.get(row.get("qc_status", ""), "#ffffff"))
                for col_index, (key, _) in enumerate(RESULT_COLUMNS):
                    item = QTableWidgetItem(row.get(key, ""))
                    item.setBackground(color)
                    item.setData(Qt.UserRole, row)
                    self.results_table.setItem(row_index, col_index, item)
            self.results_table.resizeColumnsToContents()

        def _selected_result_row(self) -> dict[str, str] | None:
            selected = self.results_table.selectedItems()
            if not selected:
                QMessageBox.information(self, "No result selected", "Select a result row first.")
                return None
            return selected[0].data(Qt.UserRole)

        def _open_report_path(self, value: str) -> None:
            if not value:
                QMessageBox.information(self, "Report not available", "This report type was not generated.")
                return
            self._open_path(Path(value))

        def _open_path(self, path: Path) -> None:
            if not path.exists():
                QMessageBox.warning(self, "File not found", str(path))
                return
            webbrowser.open(path.resolve().as_uri())


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.check_install:
        print(format_install_diagnostics(collect_install_diagnostics()))
        return 0
    try:
        require_pyside6()
    except RuntimeError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    app = QApplication(sys.argv[:1])
    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())

