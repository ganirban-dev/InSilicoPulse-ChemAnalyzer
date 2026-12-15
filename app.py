from __future__ import annotations
import os, sys, traceback, json, math, time, csv, io
from pathlib import Path
from datetime import datetime
import pandas as pd
from PySide6.QtCore import Qt, QThread, Signal, QSize, QTimer, QAbstractTableModel, QModelIndex
from PySide6.QtGui import QAction, QPixmap, QImage, QFont, QColor, QPalette, QCursor, QPainter
from PySide6.QtWidgets import (QApplication,QMainWindow,QWidget,QFrame,QLabel,QPushButton,QToolButton,
    QVBoxLayout,QHBoxLayout,QGridLayout,QSplitter,QStackedWidget,QTextEdit,QLineEdit,QListWidget,
    QListWidgetItem,QCheckBox,QGroupBox,QScrollArea,QFileDialog,QMessageBox,QProgressBar,QTableWidget,
    QTableWidgetItem,QTableView,QHeaderView,QDialog,QMenu,QComboBox,QSpinBox,QTabWidget,QStatusBar,QAbstractItemView,QInputDialog,QStyleOptionHeader,QStyle,QToolTip,QGraphicsView,QGraphicsScene,QGraphicsPixmapItem)
from rdkit import Chem
from rdkit.Chem import Draw, AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from src.analysis_tools import (pairwise_similarity, butina_cluster, murcko_scaffolds, activity_cliffs, pca_projection, clean_descriptor_matrix, descriptor_statistics, descriptor_vif, maximum_common_substructure, rgroup_decomposition, matched_molecular_pairs, nearest_neighbor_applicability_domain, qsar_scaffold_model, run_publication_qsar, detect_activity_endpoints, descriptor_embedding, conformer_ensemble, generate_research_pdf)
from src.chem_core import (MoleculeRecord,parse_smiles_text,load_structure_file,rdkit_descriptor_catalog,
    calculate_rdkit,mordred_descriptor_catalog,calculate_mordred,calculate_padel_batch,prepare_3d,padel_descriptor_catalog,java_executable,find_padel_jar,standardize_record,application_root)

def draw_padded_molecule(mol, size):
    """Render a molecule on an opaque light canvas so bonds remain visible in dark UI cards.

    RDKit's transparent drawing background was previously converted directly to RGB,
    which made transparent pixels black. Black bond strokes then disappeared against
    the application's dark gallery. Always paint an opaque, near-white canvas first.
    """
    from PIL import Image
    import io
    width, height = int(size[0]), int(size[1])
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.padding = 0.15
    opts.clearBackground = True
    opts.setBackgroundColour((0.975, 0.982, 0.992, 1.0))
    opts.bondLineWidth = max(2.0, min(width, height) / 90.0)
    opts.scaleBondWidth = True
    opts.addAtomIndices = False
    opts.fixedBondLength = 28 if min(width, height) < 200 else 42
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    image = Image.open(io.BytesIO(drawer.GetDrawingText())).convert('RGB')
    # Guarantee a stable, opaque RGB image for Qt thumbnails, clipboard and PNG export.
    if image.size != (width, height):
        image = image.resize((width, height), Image.Resampling.LANCZOS)
    return image

APP_NAME='InSilicoPulse ChemAnalyzer'
APP_VERSION='0.1.0'
APP_DISPLAY_VERSION='0.1.0'

STYLE=r'''
QWidget { background:#080D1A; color:#E8F0FC; font-family:'Segoe UI'; font-size:10pt; }
QMainWindow { background:#080D1A; }
QFrame#Sidebar { background:#0B1324; border:0; }
QFrame#Topbar { background:transparent; border:0; }
QFrame#JobBar { background:transparent; border:0; }
QLabel { background:transparent; border:0; padding:0; }
QLabel#BrandTitle { background:transparent; border:0; padding:0; color:#42E6F2; font-size:17pt; font-weight:800; }
QLabel#BrandVersion { background:transparent; border:0; padding:0; color:#8EA4C2; font-size:8pt; letter-spacing:1px; }
QLabel#SidebarFooter { background:transparent; border:0; padding:0; color:#7186A3; font-size:8pt; }
QLabel#TopbarStatus { background:transparent; border:0; padding:0 8px; color:#8EA4C2; }
QLabel#JobLabel { background:transparent; border:0; padding:0; color:#B8C9DF; }
QStatusBar { background:transparent; border:0; }
QStatusBar::item { border:0; }
QFrame#Panel { background:#0C1525; border:1px solid #1A2940; border-radius:12px; }
QGroupBox { background:transparent; border:0; margin-top:12px; padding:14px 4px 8px 4px; font-weight:600; }
QGroupBox::title { subcontrol-origin:margin; left:4px; padding:0 4px; color:#9CB2D2; }
QPushButton { background:#14243C; border:1px solid #2A4264; border-radius:8px; padding:9px 14px; color:#EAF3FF; }
QPushButton:hover { background:#1B3554; border-color:#00CFE8; }
QPushButton:disabled { color:#64748B; background:#111A2A; }
QPushButton#Primary { background:#007F91; border:1px solid #00D4E8; font-weight:700; }
QPushButton#Primary:hover { background:#0097A9; }
QPushButton#Nav { text-align:left; padding:12px 14px; border:0; background:transparent; color:#A9B9D1; }
QPushButton#Nav:checked { background:#102A40; color:#42E7F5; border-left:3px solid #00D5E9; }
QLineEdit,QTextEdit,QComboBox,QSpinBox { background:#0A1220; border:1px solid #1B2A40; border-radius:7px; padding:8px; selection-background-color:#087E91; }
QLineEdit:focus,QTextEdit:focus { border:1px solid #00CFE8; background:#0B1727; }
QListWidget,QTableWidget { background:#091221; border:1px solid #20304A; border-radius:9px; gridline-color:#1C2A40; alternate-background-color:#0D192B; }
QHeaderView::section { background:#13233A; color:#BFD0E7; padding:8px; border:0; border-right:1px solid #233650; font-weight:600; }
QCheckBox { spacing:8px; color:#DCE8F8; }
QCheckBox::indicator { width:16px; height:16px; }
QCheckBox::indicator:unchecked { border:1px solid #536984; background:#0A1424; border-radius:4px; }
QCheckBox::indicator:checked { border:1px solid #00D5E9; background:#00889A; border-radius:4px; }
QProgressBar { border:1px solid #263954; border-radius:7px; text-align:center; background:#08111F; color:#EAF7FF; height:18px; }
QProgressBar::chunk { background:qlineargradient(x1:0,y1:0,x2:1,y2:0,stop:0 #087F91,stop:0.55 #00D4E8,stop:1 #38E6C5); border-radius:6px; }
QScrollBar:vertical { background:#0A1424; width:11px; margin:2px; }
QScrollBar::handle:vertical { background:#304763; border-radius:5px; min-height:28px; }
QScrollBar::handle:vertical:hover { background:#00AFC3; }
QTabWidget::pane { border:0; background:transparent; }
QTabBar::tab { background:#101D31; padding:9px 16px; border-top-left-radius:7px; border-top-right-radius:7px; margin-right:3px; }
QTabBar::tab:selected { background:#087D8E; }
QLabel#Muted { color:#8EA4C2; }
QLabel#Hero { color:#F5FAFF; font-size:22pt; font-weight:700; }
QLabel#Metric { color:#43E3EF; font-size:20pt; font-weight:700; }
'''

def fit_window_to_available_screen(window, width_ratio=0.94, height_ratio=0.90, preferred_width=None, preferred_height=None, minimum_width=760, minimum_height=540):
    """Size a top-level window to the usable desktop area without oversized minimums."""
    screen = QApplication.primaryScreen()
    if screen is None:
        if preferred_width and preferred_height:
            window.resize(preferred_width, preferred_height)
        return
    area = screen.availableGeometry()
    max_w = max(640, int(area.width() * width_ratio))
    max_h = max(480, int(area.height() * height_ratio))
    want_w = preferred_width or window.sizeHint().width()
    want_h = preferred_height or window.sizeHint().height()
    width = min(max_w, max(minimum_width, want_w))
    height = min(max_h, max(minimum_height, want_h))
    window.setMinimumSize(min(minimum_width, max_w), min(minimum_height, max_h))
    window.resize(width, height)
    # Centre in the available desktop area, respecting taskbar/dock geometry.
    x = area.x() + max(0, (area.width() - width) // 2)
    y = area.y() + max(0, (area.height() - height) // 2)
    window.move(x, y)


class DataFrameModel(QAbstractTableModel):
    """Lazy table model: Qt requests only visible cells, avoiding millions of widgets."""
    def __init__(self, frame, parent=None):
        super().__init__(parent); self.frame=frame
    def rowCount(self, parent=QModelIndex()): return 0 if parent.isValid() else len(self.frame)
    def columnCount(self, parent=QModelIndex()): return 0 if parent.isValid() else len(self.frame.columns)
    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid(): return None
        if role==Qt.DisplayRole:
            value=self.frame.iat[index.row(),index.column()]
            try:
                if pd.isna(value): return ''
            except Exception: pass
            if isinstance(value,(float,int)) and not isinstance(value,bool): return f'{value:.6g}' if isinstance(value,float) else str(value)
            return str(value)
        if role==Qt.ForegroundRole and index.column()<2: return QColor('#54DDEB')
        if role==Qt.BackgroundRole and index.row()%2==1: return QColor('#161E2E')
        if role==Qt.BackgroundRole and index.row()%2==0: return QColor('#0B1423')
        if role==Qt.ToolTipRole and index.column()>=2: return str(self.frame.columns[index.column()])
        return None
    def sort(self, column, order=Qt.AscendingOrder):
        if not 0 <= column < len(self.frame.columns): return
        self.layoutAboutToBeChanged.emit()
        name=self.frame.columns[column]
        try: self.frame=self.frame.sort_values(name, ascending=(order==Qt.AscendingOrder), kind='mergesort', na_position='last').reset_index(drop=True)
        except Exception: self.frame=self.frame.assign(_sort_key=self.frame[name].astype(str)).sort_values('_sort_key',ascending=(order==Qt.AscendingOrder),kind='mergesort').drop(columns=['_sort_key']).reset_index(drop=True)
        self.layoutChanged.emit()
    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if orientation==Qt.Horizontal and role==Qt.ToolTipRole: return str(self.frame.columns[section])
        if role!=Qt.DisplayRole: return None
        return str(self.frame.columns[section]) if orientation==Qt.Horizontal else str(section+1)

class ElidingHeaderView(QHeaderView):
    pass

class ParseWorker(QThread):
    parsed=Signal(object,object,str)
    def __init__(self, text=None, path=None): super().__init__(); self.text=text; self.path=path
    def run(self):
        try:
            if self.path: records,errors=load_structure_file(self.path)
            else: records,errors=parse_smiles_text(self.text or '')
            self.parsed.emit(records,errors,'')
        except Exception as e: self.parsed.emit([],[],str(e))

class CatalogWorker(QThread):
    ready=Signal(object,object,str)
    def __init__(self, include_3d=False): super().__init__(); self.include_3d=include_3d
    def run(self):
        try:
            rd=rdkit_descriptor_catalog()
            try: md=mordred_descriptor_catalog(self.include_3d)
            except Exception: md=[]
            self.ready.emit(rd,md,'')
        except Exception as e: self.ready.emit([],[],str(e))

class JobWorker(QThread):
    progress=Signal(int,str); partial_data=Signal(object); finished_data=Signal(object); failed=Signal(str)
    def __init__(self, records, engines, rdkit_names, mordred_names, padel_names, do_fp, do_3d, threads, standardize_options=None):
        super().__init__(); self.records=records; self.engines=engines; self.rdkit_names=rdkit_names
        self.mordred_names=mordred_names; self.padel_names=padel_names; self.do_fp=do_fp; self.do_3d=do_3d; self.threads=threads; self.standardize_options=standardize_options or {}; self._cancel=False
    def cancel(self): self._cancel=True
    def run(self):
        try:
            records=[]; raw_total=max(1,len(self.records))
            for i,r in enumerate(self.records):
                if self._cancel: raise RuntimeError('Calculation cancelled by user.')
                records.append(standardize_record(r, **self.standardize_options))
                self.progress.emit(int((i+1)/raw_total*5),f'Standardizing structures: {i+1}/{len(self.records)}')
            total=max(1,len(records)); active=[e for e in ('PaDEL-Descriptor','RDKit','Mordred') if e in self.engines]
            unit=95.0/max(1,len(active)); rows=[{'Molecule ID':r.molecule_id,'SMILES':r.smiles,**(r.metadata or {})} for r in records]
            base=pd.DataFrame(rows).set_index(['Molecule ID','SMILES'])
            for stage,engine in enumerate(active):
                start=5+stage*unit; end=5+(stage+1)*unit
                if self._cancel: raise RuntimeError('Calculation cancelled by user.')
                if engine=='PaDEL-Descriptor':
                    self.progress.emit(int(start),'Starting PaDEL engine')
                    padel=calculate_padel_batch(records,Path.cwd(),self.padel_names,self.threads,
                        lambda p,m:self.progress.emit(min(99,int(start+(p/100.0)*unit)),m),lambda:self._cancel)
                    if 'Molecule ID' in padel.columns: padel=padel.drop(columns=['Molecule ID'])
                    if len(padel)!=len(self.records): raise RuntimeError(f'PaDEL returned {len(padel)} rows for {len(self.records)} input molecules. Check the PaDEL log and input records.')
                    padel.index=base.index; base=base.join(padel.add_prefix('PaDEL::'),how='left')
                elif engine=='RDKit':
                    self.progress.emit(int(start),'Calculating RDKit descriptors'); data=[]
                    for i,r in enumerate(records):
                        if self._cancel: raise RuntimeError('Calculation cancelled by user.')
                        rdrec=r
                        if self.do_3d and any(n in self.rdkit_names for n in ('PMI1','PMI2','PMI3','NPR1','NPR2','RadiusOfGyration')):
                            try: rdrec=MoleculeRecord(r.molecule_id,r.smiles,prepare_3d(r.mol),r.source_row)
                            except Exception: pass
                        data.append(calculate_rdkit(rdrec,self.rdkit_names,self.do_fp))
                        done=i+1
                        self.progress.emit(int(start+(done/total)*unit),f'RDKit: {done}/{total} molecules')
                        stride=max(1,total//40)
                        if done==1 or done%stride==0 or done==total:
                            partial=base.iloc[:done].join(pd.DataFrame(data,index=base.index[:done]),how='left').reset_index()
                            self.partial_data.emit(partial)
                    base=base.join(pd.DataFrame(data,index=base.index),how='left')
                elif engine=='Mordred':
                    self.progress.emit(int(start),'Calculating Mordred descriptors'); data=[]
                    for i,r in enumerate(records):
                        if self._cancel: raise RuntimeError('Calculation cancelled by user.')
                        try: data.append(calculate_mordred(r,self.mordred_names,self.do_3d))
                        except Exception as e: data.append({'Mordred::CalculationError':str(e)})
                        done=i+1
                        self.progress.emit(int(start+(done/total)*unit),f'Mordred: {done}/{total} molecules')
                        stride=max(1,total//40)
                        if done==1 or done%stride==0 or done==total:
                            partial=base.iloc[:done].join(pd.DataFrame(data,index=base.index[:done]),how='left').reset_index()
                            self.partial_data.emit(partial)
                    base=base.join(pd.DataFrame(data,index=base.index),how='left')
            base=base.reset_index(); self.progress.emit(100,'Completed'); self.finished_data.emit(base)
        except Exception as e: self.failed.emit(str(e)+'\n\n'+traceback.format_exc(limit=5))

class ZoomGraphicsView(QGraphicsView):
    """Lightweight 2D molecular canvas with wheel/touchpad zoom and drag-to-pan."""
    def __init__(self, pixmap, parent=None):
        self.scene_obj=QGraphicsScene()
        super().__init__(self.scene_obj,parent)
        self.pixmap_item=QGraphicsPixmapItem(pixmap)
        self.scene_obj.addItem(self.pixmap_item)
        self.setRenderHints(self.renderHints() | QPainter.Antialiasing | QPainter.SmoothPixmapTransform)
        self.setBackgroundBrush(QColor('#F7F9FC'))
        self.setFrameShape(QFrame.NoFrame)
        self.setDragMode(QGraphicsView.ScrollHandDrag)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.setResizeAnchor(QGraphicsView.AnchorViewCenter)
        self.setViewportUpdateMode(QGraphicsView.MinimalViewportUpdate)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self._fitted=False
    def fit_structure(self):
        self.resetTransform()
        self.fitInView(self.pixmap_item,Qt.KeepAspectRatio)
        self._fitted=True
    def resizeEvent(self,event):
        super().resizeEvent(event)
        if not self._fitted: QTimer.singleShot(0,self.fit_structure)
    def wheelEvent(self,event):
        delta=event.angleDelta().y()
        if delta:
            factor=1.18 if delta>0 else 1/1.18
            self.scale(factor,factor)
            event.accept()
        else: super().wheelEvent(event)

class ConformerWorker(QThread):
    ready=Signal(object,str)
    def __init__(self, smiles):
        super().__init__(); self.smiles=smiles
    def run(self):
        try:
            mol=Chem.MolFromSmiles(self.smiles)
            if mol is None: raise RuntimeError('The molecule could not be parsed for 3D generation.')
            mol=Chem.AddHs(mol); params=AllChem.ETKDGv3(); params.randomSeed=0xF00D; params.numThreads=1
            status=AllChem.EmbedMolecule(mol,params)
            if status!=0: raise RuntimeError('3D conformer generation failed for this molecule.')
            try: AllChem.MMFFOptimizeMolecule(mol,maxIters=200)
            except Exception:
                try: AllChem.UFFOptimizeMolecule(mol,maxIters=200)
                except Exception: pass
            conf=mol.GetConformer(); coords=conf.GetPositions()
            payload={'coords':coords,'elements':[a.GetSymbol() for a in mol.GetAtoms()],
                     'bonds':[(b.GetBeginAtomIdx(),b.GetEndAtomIdx(),b.GetBondTypeAsDouble()) for b in mol.GetBonds()]}
            self.ready.emit(payload,'')
        except Exception as exc: self.ready.emit(None,str(exc))

class AnalysisWorker(QThread):
    completed=Signal(object)
    failed=Signal(str)
    progress=Signal(int,str)
    def __init__(self, fn, parent=None, with_progress=False):
        super().__init__(parent); self.fn=fn; self.with_progress=with_progress
    def run(self):
        try:
            result=self.fn(self.progress.emit) if self.with_progress else self.fn()
            self.completed.emit(result)
        except Exception as exc: self.failed.emit(str(exc))

class MoleculeCard(QFrame):
    double_clicked=Signal(object)
    remove_requested=Signal(object)
    def __init__(self, rec, parent=None):
        super().__init__(parent); self.rec=rec; self.setObjectName('Panel'); self.setMinimumHeight(112)
        lay=QHBoxLayout(self); lay.setContentsMargins(10,8,10,8)
        pix=draw_padded_molecule(rec.mol,(145,90))
        from PIL import ImageQt
        qpix=QPixmap.fromImage(ImageQt.ImageQt(pix))
        img=QLabel(); img.setPixmap(qpix); img.setFixedSize(150,94); img.setScaledContents(True); lay.addWidget(img)
        col=QVBoxLayout(); title=QLabel(rec.molecule_id); title.setStyleSheet('font-weight:700;color:#F1F7FF')
        smi=QLabel(rec.smiles); smi.setWordWrap(False); smi.setTextInteractionFlags(Qt.TextSelectableByMouse); smi.setToolTip(rec.smiles); smi.setStyleSheet('color:#8FA7C6;font-size:8pt'); smi.setMaximumHeight(22)
        col.addWidget(title); col.addWidget(smi); col.addStretch(); lay.addLayout(col,1); remove=QToolButton(); remove.setText('×'); remove.setToolTip('Remove this molecule from the current input set'); remove.clicked.connect(lambda:self.remove_requested.emit(self.rec)); lay.addWidget(remove)
        self.setContextMenuPolicy(Qt.CustomContextMenu); self.customContextMenuRequested.connect(self.menu)
    def mouseDoubleClickEvent(self,event):
        self.double_clicked.emit(self.rec)
        super().mouseDoubleClickEvent(event)
    def menu(self,pos):
        m=QMenu(self); a=m.addAction('Copy SMILES'); b=m.addAction('Copy molecule ID'); chosen=m.exec(self.mapToGlobal(pos))
        if chosen==a: QApplication.clipboard().setText(self.rec.smiles)
        elif chosen==b: QApplication.clipboard().setText(self.rec.molecule_id)

class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__(); self.setWindowTitle(f'{APP_NAME} · {APP_VERSION}'); fit_window_to_available_screen(self,0.96,0.93,1440,920,800,560)
        self.records=[]; self.input_errors=[]; self._metadata_by_structure={}; self._source_columns=[]; self._source_table_frame=pd.DataFrame(); self.result_gallery_shown=0; self._results_ui_loaded=False; self._plots_dirty=True; self.results=None; self.original_results=None; self.last_chem_analysis=None; self.worker=None; self.catalog_worker=None; self.parse_worker=None; self.pending_file=None; self.parse_pending=False; self.gallery_shown=0; self._job_message=''; self._activity_frame=0; self._activity_frames=['◴','◷','◶','◵']; self.activity_timer=QTimer(self); self.activity_timer.setInterval(150); self.activity_timer.timeout.connect(self._animate_job_status); self._viewer_workers=[]; self._next_step_seconds=3; self.auto_next_timer=QTimer(self); self.auto_next_timer.setInterval(1000); self.auto_next_timer.timeout.connect(self._advance_countdown); self._build(); self.analysis_worker=None; self.recovery_timer=QTimer(self); self.recovery_timer.setInterval(180000); self.recovery_timer.timeout.connect(self._write_recovery_snapshot); self.recovery_timer.start(); QTimer.singleShot(1400,self._offer_recovery_snapshot); self.catalog_worker=CatalogWorker(False); self.catalog_worker.ready.connect(self.on_catalog_ready); self.catalog_worker.start()
    def _build(self):
        root=QWidget(); self.setCentralWidget(root); main=QHBoxLayout(root); main.setContentsMargins(0,0,0,0); main.setSpacing(0)
        side=QFrame(); side.setObjectName('Sidebar'); side.setFixedWidth(225); sl=QVBoxLayout(side); sl.setContentsMargins(15,20,15,18)
        brand=QLabel('InSilicoPulse'); brand.setObjectName('BrandTitle'); sl.addWidget(brand)
        sub=QLabel(f'CHEMANALYZER  ·  {APP_VERSION}'); sub.setObjectName('BrandVersion'); sl.addWidget(sub); sl.addSpacing(28)
        self.stack=QStackedWidget(); self.pages=[]
        for i,(label,icon) in enumerate([('Molecule Input','01'),('Descriptor Studio','02'),('Results Workspace','03'),('About & Diagnostics','04')]):
            b=QPushButton(f'{icon}   {label}'); b.setObjectName('Nav'); b.setCheckable(True); b.clicked.connect(lambda checked,idx=i:self.navigate(idx)); sl.addWidget(b); self.pages.append(b)
        self.pages[0].setChecked(True); sl.addStretch()
        footer=QLabel('OFFLINE SCIENTIFIC WORKSPACE\nWindows 10 / 11 · 64-bit'); footer.setObjectName('SidebarFooter'); sl.addWidget(footer)
        main.addWidget(side); content=QVBoxLayout(); content.setContentsMargins(22,18,22,14); content.setSpacing(14); main.addLayout(content,1)
        top=QFrame(); top.setObjectName('Topbar'); top.setFixedHeight(52); tl=QHBoxLayout(top); tl.setContentsMargins(14,5,14,5)
        self.page_title=QLabel('Molecule Input'); self.page_title.setStyleSheet('font-size:14pt;font-weight:700'); tl.addWidget(self.page_title); tl.addStretch()
        self.status_label=QLabel('Ready · Offline'); self.status_label.setObjectName('TopbarStatus'); tl.addWidget(self.status_label); self.save_session_btn=QPushButton('Save Session'); self.save_session_btn.clicked.connect(self.save_session); tl.addWidget(self.save_session_btn); self.load_session_btn=QPushButton('Load Session'); self.load_session_btn.clicked.connect(self.load_session); tl.addWidget(self.load_session_btn); content.addWidget(top)
        self.stack.addWidget(self.input_page()); self.stack.addWidget(self.engine_page()); self.stack.addWidget(self.results_page()); self.stack.addWidget(self.about_page()); content.addWidget(self.stack,1)
        bottom=QFrame(); bottom.setObjectName('JobBar'); bl=QHBoxLayout(bottom); bl.setContentsMargins(12,8,12,8)
        self.job_label=QLabel('No active job'); self.job_label.setObjectName('JobLabel'); self.job_label.setMinimumWidth(190); bl.addWidget(self.job_label)
        self.progress=QProgressBar(); self.progress.setRange(0,100); self.progress.setValue(0); self.progress.hide(); bl.addWidget(self.progress,1)
        self.progress_text=QLabel('0%'); self.progress_text.setMinimumWidth(55); self.progress_text.hide(); bl.addWidget(self.progress_text)
        self.cancel_btn=QPushButton('Cancel job'); self.cancel_btn.setEnabled(False); self.cancel_btn.hide(); self.cancel_btn.clicked.connect(self.cancel_job); bl.addWidget(self.cancel_btn)
        self.next_step_btn=QPushButton('Open results now'); self.next_step_btn.hide(); self.next_step_btn.clicked.connect(self._open_results_now); bl.addWidget(self.next_step_btn)
        content.addWidget(bottom)
        self.statusBar().showMessage('Ready. Load molecules to begin.')
    def navigate(self,i):
        # Switch pages first. Heavy table/gallery/plot preparation is deferred so a
        # navigation click is never held hostage by rendering or analysis work.
        self.stack.setCurrentIndex(i); self.page_title.setText(['Molecule Input','Descriptor Studio','Results Workspace','About & Diagnostics'][i])
        for n,b in enumerate(self.pages): b.setChecked(n==i)
        if i==2 and self.results is not None and not self._results_ui_loaded:
            QTimer.singleShot(0,self.populate_results)
    def input_page(self):
        page=QWidget(); outer=QVBoxLayout(page); outer.setContentsMargins(0,0,0,0); outer.setSpacing(12)
        hero=QHBoxLayout(); col=QVBoxLayout(); h=QLabel('Molecular data intake'); h.setObjectName('Hero'); p=QLabel('Paste SMILES or import a compound library. Structures are validated before calculation.'); p.setObjectName('Muted'); col.addWidget(h); col.addWidget(p); hero.addLayout(col); hero.addStretch()
        self.molecule_count=QLabel('0 molecules'); self.molecule_count.setObjectName('Metric'); hero.addWidget(self.molecule_count); outer.addLayout(hero)
        split=QSplitter(Qt.Horizontal); left=QWidget(); ll=QVBoxLayout(left); ll.setContentsMargins(0,0,0,0)
        box=QGroupBox('Paste SMILES'); bx=QVBoxLayout(box)
        self.smiles_edit=QTextEdit(); self.smiles_edit.setPlaceholderText('Paste one SMILES per line.\nOptional formats:\nCCO\naspirin,CC(=O)Oc1ccccc1C(=O)O\nCHEMBL25\\tCCO'); self.preview_timer=QTimer(self); self.preview_timer.setSingleShot(True); self.preview_timer.setInterval(450); self.preview_timer.timeout.connect(self.preview_text); self.smiles_edit.textChanged.connect(self.schedule_preview); self.smiles_edit.setMinimumHeight(118); bx.addWidget(self.smiles_edit)
        row=QHBoxLayout(); load=QPushButton('Import file…'); load.clicked.connect(self.open_file); clear=QPushButton('Clear input'); clear.clicked.connect(self.clear_input); preview=QPushButton('Preview original columns'); preview.setEnabled(False); preview.clicked.connect(self.open_source_preview); self.source_preview_btn=preview; validate=QPushButton('Validate Preview'); validate.clicked.connect(self.preview_text); row.addWidget(load); row.addWidget(clear); row.addWidget(preview); row.addStretch(); row.addWidget(validate); bx.addLayout(row); ll.addWidget(box)
        info=QLabel('Supported imports: SMILES / SMI / TXT, CSV, TSV, XLSX, SDF, MOL and MOL2. For CSV/Excel, use a SMILES column; ID or Name is optional.'); info.setWordWrap(True); info.setObjectName('Muted'); ll.addWidget(info)
        std=QGroupBox('Optional structure standardization (applied to calculation copy)'); stl=QHBoxLayout(std); self.strip_salts_cb=QCheckBox('Strip salts'); self.neutralize_cb=QCheckBox('Neutralize charges'); self.tautomer_cb=QCheckBox('Canonicalize tautomers'); stl.addWidget(self.strip_salts_cb); stl.addWidget(self.neutralize_cb); stl.addWidget(self.tautomer_cb); ll.addWidget(std)
        self.error_label=QLabel('No input errors.'); self.error_label.setWordWrap(True); self.error_label.setStyleSheet('color:#89A6C9'); ll.addWidget(self.error_label); ll.addStretch(); split.addWidget(left)
        right=QWidget(); rl=QVBoxLayout(right); rl.setContentsMargins(0,0,0,0); rhead=QHBoxLayout(); rhead.addWidget(QLabel('Molecule structure gallery')); self.gallery_search=QLineEdit(); self.gallery_search.setPlaceholderText('Search molecule ID or SMILES…'); self.gallery_search.textChanged.connect(self.filter_gallery); rhead.addWidget(self.gallery_search,1); self.gallery_search.setMaximumWidth(300); self.gallery_search.setClearButtonEnabled(True); rhead.addStretch(); self.gallery_count=QLabel('0 structures'); self.gallery_count.setObjectName('Muted'); rhead.addWidget(self.gallery_count); rl.addLayout(rhead)
        self.gallery=QListWidget(); self.gallery.setViewMode(QListWidget.ListMode); self.gallery.setSpacing(7); self.gallery.setUniformItemSizes(False); self.gallery.verticalScrollBar().valueChanged.connect(self.gallery_scroll); self.gallery.setContextMenuPolicy(Qt.CustomContextMenu); self.gallery.customContextMenuRequested.connect(self.gallery_menu); self.gallery.itemDoubleClicked.connect(self.show_structure); rl.addWidget(self.gallery,1)
        tip=QLabel('Right-click a molecule to copy its SMILES or ID. Double-click to enlarge its 2D structure.'); tip.setObjectName('Muted'); tip.setWordWrap(True); rl.addWidget(tip); split.addWidget(right); split.setSizes([560,620]); outer.addWidget(split,1)
        actions=QHBoxLayout(); actions.addStretch(); nextb=QPushButton('Continue to descriptor selection  →'); nextb.setObjectName('Primary'); nextb.clicked.connect(self.go_engines); actions.addWidget(nextb); outer.addLayout(actions)
        self.preview_text(); return page
    def engine_page(self):
        page=QWidget(); outer=QVBoxLayout(page); outer.setContentsMargins(0,0,0,0); outer.setSpacing(12)
        h=QLabel('Configure descriptor calculation'); h.setObjectName('Hero'); outer.addWidget(h)
        p=QLabel('Choose one engine, several engines, or calculate the full supported descriptor set.'); p.setObjectName('Muted'); outer.addWidget(p)
        split=QSplitter(Qt.Horizontal); left=QWidget(); ll=QVBoxLayout(left); ll.setContentsMargins(0,0,0,0)
        eng=QGroupBox('Calculation engines'); el=QVBoxLayout(eng)
        self.engine_boxes={}
        for name,desc in [('PaDEL-Descriptor','1D/2D, 3D and fingerprint calculation through the PaDEL Java engine.'),('RDKit','Molecular descriptors, Morgan fingerprints, MACCS keys and cheminformatics utilities.'),('Mordred','Large 2D/3D descriptor collection (community-maintained distribution).')]:
            cb=QCheckBox(name); cb.setStyleSheet('font-weight:700'); self.engine_boxes[name]=cb; el.addWidget(cb); d=QLabel(desc); d.setObjectName('Muted'); d.setWordWrap(True); d.setContentsMargins(24,0,0,8); el.addWidget(d)
        self.engine_boxes['RDKit'].setChecked(True); self.engine_boxes['PaDEL-Descriptor'].stateChanged.connect(self.engine_changed); self.engine_boxes['RDKit'].stateChanged.connect(self.engine_changed); self.engine_boxes['Mordred'].stateChanged.connect(self.engine_changed); self.engine_boxes['PaDEL-Descriptor'].setEnabled(find_padel_jar() is not None)
        ll.addWidget(eng)
        opts=QGroupBox('Calculation options'); ol=QVBoxLayout(opts); self.fp_cb=QCheckBox('Include molecular fingerprints'); self.fp_cb.setChecked(True); ol.addWidget(self.fp_cb); self.three_cb=QCheckBox('Generate 3D conformers for RDKit / Mordred 3D descriptors'); ol.addWidget(self.three_cb)
        hr=QHBoxLayout(); hr.addWidget(QLabel('PaDEL worker threads')); self.thread_spin=QSpinBox(); self.thread_spin.setRange(1,max(1,os.cpu_count() or 2)); self.thread_spin.setValue(max(1,min(4,(os.cpu_count() or 2)-1))); hr.addWidget(self.thread_spin); hr.addStretch(); ol.addLayout(hr); ll.addWidget(opts); ll.addStretch(); split.addWidget(left)
        right=QWidget(); rr=QVBoxLayout(right); rr.setContentsMargins(0,0,0,0); dh=QHBoxLayout(); dh.addWidget(QLabel('Individual descriptor selection')); dh.addStretch(); self.desc_count=QLabel('Select an engine'); self.desc_count.setObjectName('Muted'); dh.addWidget(self.desc_count); rr.addLayout(dh)
        searchrow=QHBoxLayout(); self.desc_search=QLineEdit(); self.desc_search.setPlaceholderText('Search descriptor name or keyword…'); self.desc_search.textChanged.connect(self.filter_descriptors); searchrow.addWidget(self.desc_search,1)
        self.desc_category=QComboBox(); self.desc_category.addItems(['All categories','Constitutional','Physicochemical','Topological','Electronic','Hydrogen bonding','3D / Shape','Other']); self.desc_category.currentTextChanged.connect(self.filter_descriptors); searchrow.addWidget(self.desc_category); rr.addLayout(searchrow)
        presets=QHBoxLayout(); presets.addWidget(QLabel('Presets:'));
        for label,key in [('Lipinski Ro5','lipinski'),("Veber's Rules",'veber'),('Physicochemical','admet'),('Constitutional','constitutional'),('Topological','topological'),('3D Shape','shape'),('All RDKit','all')]:
            pb=QPushButton(label); pb.setToolTip(f'Apply the {label} descriptor selection'); pb.clicked.connect(lambda _,k=key:self.apply_preset(k)); presets.addWidget(pb)
        presets.addStretch(); rr.addLayout(presets); self.desc_tabs=QTabWidget(); self.desc_lists={}
        for key in ('RDKit','Mordred','PaDEL-Descriptor'):
            w=QWidget(); wl=QVBoxLayout(w); controls=QHBoxLayout(); allb=QPushButton('Select all'); noneb=QPushButton('Select none'); allb.clicked.connect(lambda _,k=key:self.set_all_descriptors(k,True)); noneb.clicked.connect(lambda _,k=key:self.set_all_descriptors(k,False)); controls.addWidget(allb); controls.addWidget(noneb); controls.addStretch(); wl.addLayout(controls)
            lst=QListWidget(); lst.setSelectionMode(QAbstractItemView.NoSelection); lst.itemChanged.connect(self.update_descriptor_summary); lst.itemClicked.connect(self.show_descriptor_detail); lst.setMouseTracking(True); wl.addWidget(lst,1); self.desc_lists[key]=lst; self.desc_tabs.addTab(w,key)
        rr.addWidget(self.desc_tabs,1)
        self.descriptor_detail=QLabel('Select a descriptor to inspect its category, calculation engine and available definition.'); self.descriptor_detail.setWordWrap(True); self.descriptor_detail.setMinimumHeight(54); self.descriptor_detail.setObjectName('Muted'); rr.addWidget(self.descriptor_detail)
        setrow=QHBoxLayout(); save_set=QPushButton('Save selection…'); load_set=QPushButton('Load selection…'); export_cat=QPushButton('Export catalogue…'); save_set.clicked.connect(self.save_descriptor_set); load_set.clicked.connect(self.load_descriptor_set); export_cat.clicked.connect(self.export_descriptor_catalogue); setrow.addWidget(save_set); setrow.addWidget(load_set); setrow.addWidget(export_cat); setrow.addStretch(); rr.addLayout(setrow)
        split.addWidget(right); split.setSizes([370,800]); outer.addWidget(split,1)
        bottom=QHBoxLayout(); self.run_btn=QPushButton('▶  Run descriptor calculation'); self.run_btn.setObjectName('Primary'); self.run_btn.clicked.connect(self.start_job); back=QPushButton('← Back to molecules'); back.clicked.connect(lambda:self.navigate(0)); bottom.addWidget(back); bottom.addStretch(); bottom.addWidget(self.run_btn); outer.addLayout(bottom)
        self.desc_tabs.currentChanged.connect(self.engine_tab_changed); self.desc_tabs.currentChanged.connect(lambda *_:self.update_descriptor_summary()); self.desc_lists['RDKit'].addItem('Loading descriptor catalog…'); self.desc_lists['Mordred'].addItem('Loading descriptor catalog…'); self.engine_changed(); self.three_cb.stateChanged.connect(lambda *_: self.reload_mordred_catalog(self.three_cb.isChecked()))
        self.fill_padel_descriptor_list()
        return page
    def results_page(self):
        page=QWidget(); outer=QVBoxLayout(page); outer.setContentsMargins(0,0,0,0); outer.setSpacing(10)
        top=QHBoxLayout(); title=QLabel('Calculation results'); title.setObjectName('Hero'); top.addWidget(title); top.addStretch(); self.result_summary=QLabel('No results yet'); self.result_summary.setObjectName('Muted'); top.addWidget(self.result_summary); outer.addLayout(top)
        self.result_tabs=QTabWidget(); self.table=QTableView(); self.table.setHorizontalHeader(ElidingHeaderView(Qt.Horizontal,self.table)); self.table.horizontalHeader().setMouseTracking(True); self.table.horizontalHeader().setSectionsClickable(True); self.table.horizontalHeader().setTextElideMode(Qt.ElideRight); self.table.horizontalHeader().setToolTip('Hover over a column heading to see its full descriptor name.'); self.table.horizontalHeader().sectionEntered.connect(self.show_column_tooltip); self.table.setAlternatingRowColors(False); self.table.setWordWrap(False); self.table.setHorizontalScrollMode(QAbstractItemView.ScrollPerPixel); self.table.setVerticalScrollMode(QAbstractItemView.ScrollPerPixel); self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive); self.table.horizontalHeader().setDefaultSectionSize(135); self.table.horizontalHeader().setStretchLastSection(False); self.table.setContextMenuPolicy(Qt.CustomContextMenu); self.table.customContextMenuRequested.connect(self.copy_table_cells); self.result_tabs.addTab(self.table,'Descriptor matrix')
        self.result_gallery=QListWidget(); self.result_gallery.setSpacing(7); self.result_gallery.verticalScrollBar().valueChanged.connect(self.result_gallery_scroll); self.result_tabs.addTab(self.result_gallery,'Molecule structures')
        self.result_log=QTextEdit(); self.result_log.setReadOnly(True); self.result_tabs.addTab(self.result_log,'Run information');
        self.plots_page=QWidget(); pl=QVBoxLayout(self.plots_page); self.plot_status=QLabel('Run a calculation to generate property distributions and correlations.'); self.plot_status.setObjectName('Muted'); pl.addWidget(self.plot_status); self.plot_canvas_holder=QVBoxLayout(); pl.addLayout(self.plot_canvas_holder,1); self.result_tabs.addTab(self.plots_page,'Plots'); self.result_tabs.currentChanged.connect(self.on_result_tab_changed)
        self.chem_page=QWidget(); ca=QVBoxLayout(self.chem_page); intro=QLabel('Explore structural relationships, chemical scaffolds, clusters and activity cliffs using the loaded molecular set.'); intro.setObjectName('Muted'); intro.setWordWrap(True); ca.addWidget(intro)
        actions=QHBoxLayout(); self.chem_similarity_btn=QPushButton('Pairwise similarity'); self.chem_similarity_btn.clicked.connect(lambda:self.run_chem_analysis('similarity')); actions.addWidget(self.chem_similarity_btn); self.chem_cluster_btn=QPushButton('Butina clustering'); self.chem_cluster_btn.clicked.connect(lambda:self.run_chem_analysis('clusters')); actions.addWidget(self.chem_cluster_btn); self.chem_scaffold_btn=QPushButton('Scaffold analysis'); self.chem_scaffold_btn.clicked.connect(lambda:self.run_chem_analysis('scaffolds')); actions.addWidget(self.chem_scaffold_btn); self.chem_mcs_btn=QPushButton('Common substructure'); self.chem_mcs_btn.clicked.connect(lambda:self.run_chem_analysis('mcs')); actions.addWidget(self.chem_mcs_btn); self.chem_rgroup_btn=QPushButton('R-group analysis'); self.chem_rgroup_btn.clicked.connect(lambda:self.run_chem_analysis('rgroup')); actions.addWidget(self.chem_rgroup_btn); self.chem_mmp_btn=QPushButton('Matched pairs'); self.chem_mmp_btn.clicked.connect(lambda:self.run_chem_analysis('mmp')); actions.addWidget(self.chem_mmp_btn); actions.addStretch(); ca.addLayout(actions)
        actrow=QHBoxLayout(); actrow.addWidget(QLabel('Activity column for SALI:')); self.chem_activity_combo=QComboBox(); self.chem_activity_combo.setMinimumWidth(240); actrow.addWidget(self.chem_activity_combo); self.chem_cliff_btn=QPushButton('Identify activity cliffs'); self.chem_cliff_btn.clicked.connect(lambda:self.run_chem_analysis('cliffs')); actrow.addWidget(self.chem_cliff_btn); self.chem_pca_btn=QPushButton('PCA projection'); self.chem_pca_btn.clicked.connect(lambda:self.run_chem_analysis('pca')); actrow.addWidget(self.chem_pca_btn); actrow.addStretch(); ca.addLayout(actrow)
        analysis2=QHBoxLayout(); self.chem_ad_btn=QPushButton('Applicability-domain proxy'); self.chem_ad_btn.clicked.connect(lambda:self.run_chem_analysis('ad')); analysis2.addWidget(self.chem_ad_btn); self.chem_stats_btn=QPushButton('Descriptor statistics'); self.chem_stats_btn.clicked.connect(lambda:self.run_chem_analysis('stats')); analysis2.addWidget(self.chem_stats_btn); self.chem_vif_btn=QPushButton('VIF / multicollinearity'); self.chem_vif_btn.clicked.connect(lambda:self.run_chem_analysis('vif')); analysis2.addWidget(self.chem_vif_btn); analysis2.addStretch(); ca.addLayout(analysis2)
        analysis3=QHBoxLayout(); self.chem_qsar_btn=QPushButton('Classical QSAR (MLR / PLS)'); self.chem_qsar_btn.clicked.connect(lambda:self.run_chem_analysis('qsar')); analysis3.addWidget(self.chem_qsar_btn)
        self.chem_tsne_btn=QPushButton('t-SNE'); self.chem_tsne_btn.clicked.connect(lambda:self.run_chem_analysis('tsne')); analysis3.addWidget(self.chem_tsne_btn)
        self.chem_umap_btn=QPushButton('UMAP'); self.chem_umap_btn.clicked.connect(lambda:self.run_chem_analysis('umap')); analysis3.addWidget(self.chem_umap_btn)
        self.chem_conformer_btn=QPushButton('Conformer ensemble'); self.chem_conformer_btn.clicked.connect(lambda:self.run_chem_analysis('conformers')); analysis3.addWidget(self.chem_conformer_btn)
        self.chem_report_btn=QPushButton('Research report'); self.chem_report_btn.clicked.connect(lambda:self.run_chem_analysis('report')); analysis3.addWidget(self.chem_report_btn); analysis3.addStretch(); ca.addLayout(analysis3)
        self.chem_result_status=QLabel('Structural analyses use the current molecular set. Descriptor statistics/VIF require calculated results. SALI requires a numeric activity column in consistent units (preferably pIC50/pKi/pEC50). The applicability-domain output is a nearest-neighbour similarity proxy, not a validated AD boundary.'); self.chem_result_status.setObjectName('Muted'); self.chem_result_status.setWordWrap(True); ca.addWidget(self.chem_result_status); self.chem_table=QTableView(); self.chem_table.setAlternatingRowColors(False); self.chem_table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive); self.chem_table.setSortingEnabled(True); self.chem_table.doubleClicked.connect(self.open_chem_table_smiles); self.chem_table.setContextMenuPolicy(Qt.CustomContextMenu); self.chem_table.customContextMenuRequested.connect(self.chem_table_context_menu); self.chem_table.setToolTip('Double-click a SMILES or fragment cell to open that exact structure. Right-click any cell to copy its text, row, or identifier.'); ca.addWidget(self.chem_table,1); self.result_tabs.addTab(self.chem_page,'Cheminformatics')
        outer.addWidget(self.result_tabs,1)
        clean=QHBoxLayout(); self.drop_constant_cb=QCheckBox('Drop constant columns'); self.drop_nan_cb=QCheckBox('Remove all-NaN/error columns'); self.normalize_combo=QComboBox(); self.normalize_combo.addItems(['No normalization','Z-score','Min-Max']); self.apply_clean_btn=QPushButton('Apply cleaning'); self.apply_clean_btn.clicked.connect(self.apply_cleaning); clean.addWidget(self.drop_constant_cb); clean.addWidget(self.drop_nan_cb); clean.addWidget(QLabel('Normalize:')); clean.addWidget(self.normalize_combo); clean.addStretch(); clean.addWidget(self.apply_clean_btn); outer.addLayout(clean);
        row=QHBoxLayout(); self.export_csv=QPushButton('Export CSV'); self.export_csv.clicked.connect(lambda:self.export_result('csv')); self.export_xlsx=QPushButton('Export Excel'); self.export_xlsx.clicked.connect(lambda:self.export_result('xlsx')); self.export_pdf=QPushButton('Export PDF report'); self.export_pdf.clicked.connect(lambda:self.export_result('pdf')); self.export_html=QPushButton('Export HTML'); self.export_html.clicked.connect(lambda:self.export_result('html')); self.export_sdf=QPushButton('Export SDF'); self.export_sdf.clicked.connect(lambda:self.export_result('sdf')); self.export_csv.setEnabled(False); self.export_xlsx.setEnabled(False); self.export_pdf.setEnabled(False); self.export_html.setEnabled(False); self.export_sdf.setEnabled(False)
        for b in (self.export_csv,self.export_xlsx,self.export_pdf,self.export_html,self.export_sdf): row.addWidget(b)
        row.addStretch(); outer.addLayout(row); return page
    def run_chem_analysis(self, action):
        if action in {'qsar','tsne','umap','conformers','report'}:
            self._launch_research_analysis(action); return
        if not self.records:
            QMessageBox.information(self, 'No molecules', 'Load molecules before running cheminformatics analysis.')
            return
        smiles=[r.smiles for r in self.records]
        ids=[r.molecule_id for r in self.records]
        try:
            if action=='similarity':
                df=pairwise_similarity(smiles, kind='Morgan', metric='tanimoto')
                self.chem_result_status.setText(f'Morgan radius 2 / 2048-bit Tanimoto matrix · {len(df)} molecules.')
            elif action=='clusters':
                df=butina_cluster(smiles, cutoff=0.6)
                self.chem_result_status.setText(f'Butina clustering · Morgan fingerprints · Tanimoto similarity threshold 0.60 · {df["Cluster"].nunique() if not df.empty else 0} clusters.')
            elif action=='scaffolds':
                df=murcko_scaffolds(smiles)
                self.chem_result_status.setText(f'Murcko scaffold assignment · {df["Scaffold_SMILES"].nunique() if not df.empty else 0} unique scaffold groups (ACYCLIC included).')
            elif action=='mcs':
                info=maximum_common_substructure(smiles, timeout=10)
                df=pd.DataFrame([{'MCS_SMARTS':info['smarts'],'Atoms':info['num_atoms'],'Bonds':info['num_bonds'],'Search_Timed_Out':info['canceled']}])
                self.chem_result_status.setText('Maximum common substructure across the current input set. Element and bond-order matching; ring constraints enabled. A timeout flag means the returned core may be incomplete.')
            elif action=='rgroup':
                df=rgroup_decomposition(smiles, ids, timeout=10)
                self.chem_result_status.setText('MCS-based R-group decomposition. Review the selected common core and unmatched rows before interpreting substituent positions.')
            elif action=='mmp':
                df=matched_molecular_pairs(smiles, ids, max_cuts=3)
                self.chem_result_status.setText('RDKit MMPA enumeration using up to three cuts and exact attachment-labelled constant fragments. Review fragment rules and symmetry; this is not binary-compatible with MMPDB.')
            elif action=='ad':
                df=nearest_neighbor_applicability_domain(smiles, threshold=0.5)
                if 'Molecule_ID' in df.columns and len(ids)==len(df): df.insert(0,'Input_ID',ids)
                self.chem_result_status.setText('Morgan radius 2 / 2048-bit nearest-neighbour Tanimoto proxy, threshold 0.50. This is not a validated applicability-domain boundary.')
            elif action=='stats':
                if self.results is None: raise ValueError('Calculate or load descriptor results first.')
                df=descriptor_statistics(self.results)
                self.chem_result_status.setText('Per-descriptor statistics and quality indicators. Non-numeric fields are excluded; missing values are reported, not imputed.')
            elif action=='vif':
                if self.results is None: raise ValueError('Calculate or load descriptor results first.')
                numeric=self.results.select_dtypes(include='number')
                if numeric.shape[1]<2: raise ValueError('VIF requires at least two numeric descriptor columns.')
                if numeric.shape[1]>250: raise ValueError('VIF is limited to 250 numeric columns per run to avoid excessive computation. Filter descriptors first.')
                df=descriptor_vif(numeric)
                self.chem_result_status.setText('Variance inflation factors from complete cases using least-squares regression. Very high or infinite-like values indicate severe linear redundancy; interpret alongside sample size and descriptor chemistry.')
            elif action=='cliffs':
                if self.results is None:
                    QMessageBox.information(self,'Activity data required','Calculate descriptors or load a session containing an activity column first.')
                    return
                col=self.chem_activity_combo.currentText()
                if not col or col not in self.results.columns:
                    QMessageBox.warning(self,'Select activity column','Select a numeric activity column first.')
                    return
                values=pd.to_numeric(self.results[col],errors='coerce')
                if values.isna().any():
                    QMessageBox.warning(self,'Invalid activity values','The selected activity column contains missing or non-numeric values. Clean it or choose another column.')
                    return
                df=activity_cliffs(smiles,values.tolist(),ids,similarity_threshold=0.8,min_activity_difference=1.0)
                self.chem_result_status.setText(f'SALI-ranked activity cliffs · Morgan/Tanimoto ≥ 0.80 · activity difference ≥ 1.0 in the selected units · {len(df)} pairs.')
            elif action=='pca':
                if self.results is None:
                    QMessageBox.information(self,'Descriptor data required','Calculate descriptors before PCA.')
                    return
                numeric=self.results.select_dtypes(include='number')
                if numeric.shape[1]<1:
                    QMessageBox.warning(self,'No numeric descriptors','No numeric descriptor columns are available for PCA.')
                    return
                coords,meta=pca_projection(self.results,list(numeric.columns),2,True)
                df=pd.concat([self.results[['Molecule ID']].reset_index(drop=True) if 'Molecule ID' in self.results else pd.Series(ids,name='Molecule ID'),coords],axis=1)
                self.chem_result_status.setText('PCA using all numeric descriptor columns; median imputation and z-score scaling. Explained variance: '+', '.join(f'{v:.1%}' for v in meta['explained_variance_ratio']))
            else:
                return
            self.last_chem_analysis=df.copy()
            self.chem_table.setModel(DataFrameModel(df,self.chem_table))
            self.chem_table.resizeColumnsToContents()
            self.result_tabs.setCurrentWidget(self.chem_page)
        except Exception as exc:
            QMessageBox.critical(self,'Cheminformatics analysis failed',str(exc))

    def chem_table_context_menu(self, pos):
        index=self.chem_table.indexAt(pos)
        if not index.isValid(): return
        model=self.chem_table.model(); frame=getattr(model,'frame',None)
        if frame is None: return
        row=frame.iloc[index.row()]; column=str(frame.columns[index.column()]); value=row.iloc[index.column()]
        menu=QMenu(self)
        copy_cell=menu.addAction('Copy cell text')
        copy_row=menu.addAction('Copy entire row (tab-separated)')
        copy_id=menu.addAction('Copy molecule / pair ID')
        chosen=menu.exec(self.chem_table.viewport().mapToGlobal(pos))
        if chosen==copy_cell: QApplication.clipboard().setText('' if pd.isna(value) else str(value))
        elif chosen==copy_row: QApplication.clipboard().setText('\t'.join('' if pd.isna(v) else str(v) for v in row.tolist()))
        elif chosen==copy_id:
            id_col=next((c for c in ('Molecule_ID','Molecule ID','Molecule_A','Pair_ID','ID') if c in row.index),None)
            QApplication.clipboard().setText(str(row[id_col]) if id_col else str(row.iloc[0]))

    def open_chem_table_smiles(self, index):
        """Open only the exact SMILES/fragment represented by the double-clicked cell."""
        model=self.chem_table.model()
        if model is None or not index.isValid(): return
        frame=getattr(model,'frame',None)
        if frame is None or index.row()>=len(frame) or index.column()>=len(frame.columns): return
        row=frame.iloc[index.row()]; col=str(frame.columns[index.column()]); value=row.iloc[index.column()]
        key=col.lower()
        # Never silently substitute the core or another fragment when the user
        # clicked an empty/invalid R-group cell.
        if not any(token in key for token in ('smiles','fragment','rgroup','core','r1','r2','r3','r4')):
            self.statusBar().showMessage('Double-click a SMILES, Core or R-group fragment column to view that structure.',4500); return
        if value is None or pd.isna(value) or not str(value).strip():
            self.statusBar().showMessage(f'{col} is empty for this molecule.',3500); return
        text=str(value).strip()
        mol=Chem.MolFromSmiles(text)
        if mol is None:
            self.statusBar().showMessage(f'{col} does not contain a valid standalone SMILES.',4500); return
        id_col=next((c for c in ('Molecule_ID','Molecule ID','Molecule_A','ID') if c in row.index),None)
        name=str(row[id_col]) if id_col else f'Row {index.row()+1}'
        rec=MoleculeRecord(f'{name} · {col}',Chem.MolToSmiles(mol,canonical=True),mol,index.row()+1)
        self.show_record_structure(rec)

    def _launch_research_analysis(self, action):
        if self.worker and self.worker.isRunning():
            QMessageBox.information(self,'Descriptor calculation in progress','Wait for the current descriptor calculation to finish before starting another research analysis.'); return
        if self.analysis_worker and self.analysis_worker.isRunning():
            QMessageBox.information(self,'Analysis in progress','Wait for the current research analysis to finish.'); return
        if not self.records:
            QMessageBox.information(self,'No molecules','Load molecules before running this analysis.'); return
        smiles=[r.smiles for r in self.records]; ids=[r.molecule_id for r in self.records]
        if action in {'tsne','umap'} and self.results is None:
            QMessageBox.information(self,'Descriptor data required','Calculate descriptors first.'); return
        if action=='qsar':
            # Always expose the original imported-table columns. Endpoint recognition
            # is advisory only; manual selection is the authoritative fallback.
            input_frame=pd.DataFrame([r.metadata or {} for r in self.records])
            if input_frame.empty or not len(input_frame.columns):
                # Results retain imported source fields even if the editable SMILES
                # preview was revalidated; use those original columns as fallback.
                source_cols=[c for c in (self.results.columns if self.results is not None else []) if c not in {'Molecule ID','SMILES'} and not str(c).startswith(('RDKit::','Mordred::','PaDEL::'))]
                if source_cols and self.results is not None:
                    input_frame=self.results[source_cols].copy()
            input_columns=list(input_frame.columns)
            if not input_columns:
                QMessageBox.information(self,'Original CSV columns unavailable',
                    'No original source-data columns are attached to these molecule records. This usually happens when structures were pasted as SMILES or the editable SMILES preview was revalidated without preserving its source table. Re-import the original CSV/TSV/XLSX; ChemAnalyzer will retain the full source columns.')
                return
            detected=detect_activity_endpoints(input_frame)
            detected_map={str(item['column']):item for item in detected}

            desc_frame=self.results.drop(columns=['Molecule ID','SMILES'],errors='ignore') if self.results is not None else None
            numeric_desc=pd.DataFrame(index=range(len(smiles)))
            if desc_frame is not None:
                numeric_desc=desc_frame.select_dtypes(include='number').replace([float('inf'),float('-inf')],float('nan'))
                numeric_desc=numeric_desc.loc[:,numeric_desc.notna().any(axis=0)]
                numeric_desc=numeric_desc.loc[:,numeric_desc.nunique(dropna=True)>1]

            dlg=QDialog(self); dlg.setWindowTitle('InSilicoPulse · Classical QSAR Workbench'); dlg.setSizeGripEnabled(True); fit_window_to_available_screen(dlg,0.92,0.88,760,760,680,500)
            root=QVBoxLayout(dlg)
            intro=QLabel('Choose the biological activity directly from the imported input table. Automatic endpoint recognition is only a suggestion: every original CSV column is listed for manual selection. Select calculated molecular descriptors separately as X variables.')
            intro.setWordWrap(True); root.addWidget(intro)
            shared_note=QLabel('MLR and PLS are fitted as two distinct mathematical models. They share the same curated endpoint, selected descriptor matrix, scaffold holdout and grouped folds so their predictive results are comparable; each retains its own model-specific calculations and diagnostics.')
            shared_note.setWordWrap(True); shared_note.setObjectName('Muted'); root.addWidget(shared_note)
            tabs=QTabWidget(); root.addWidget(tabs,1)

            # Tab 1: ALL original CSV columns, including columns the heuristic cannot classify.
            endpoint_tab=QWidget(); el=QVBoxLayout(endpoint_tab)
            el.addWidget(QLabel('INPUT CSV COLUMNS · Select the experimental activity (Y) column'))
            endpoint_combo=QComboBox(); endpoint_combo.setMinimumContentsLength(22); endpoint_combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            for column_name in input_columns:
                label=str(column_name)
                endpoint_combo.addItem(label, label)  # Keep the exact source-column key as item data.
            # Start on a recognized activity-like endpoint when one is available;
            # identifiers such as 'id' must never be the default when pEC50 exists.
            preferred_endpoint=next((item['column'] for item in detected if item['endpoint']!='Other numeric candidate'), None)
            if preferred_endpoint is None and detected:
                preferred_endpoint=detected[0]['column']
            if preferred_endpoint is not None:
                preferred_index=endpoint_combo.findData(str(preferred_endpoint))
                if preferred_index>=0: endpoint_combo.setCurrentIndex(preferred_index)
            el.addWidget(QLabel('Activity endpoint (Y):'))
            el.addWidget(endpoint_combo)
            endpoint_preview=QLabel(); endpoint_preview.setWordWrap(True); endpoint_preview.setObjectName('Muted'); el.addWidget(endpoint_preview)
            def update_endpoint_preview(*_):
                col=endpoint_combo.currentData()
                if not col or col not in input_frame.columns:
                    endpoint_preview.setText('No column selected.'); return
                series=input_frame[col]
                numeric=pd.to_numeric(series,errors='coerce')
                valid=int(numeric.notna().sum()); total=len(series)
                sample=' | '.join(str(v) for v in series.dropna().head(5).tolist()) or '(no non-empty values)'
                hit=detected_map.get(col)
                auto=f"AUTOMATIC SUGGESTION: {hit['endpoint']}" if hit else 'AUTOMATIC RECOGNITION: no match — manual selection is available.'
                endpoint_preview.setText(f"SELECTED ACTIVITY COLUMN: {col}\n{auto}\nOriginal values: {series.notna().sum()}/{total} non-empty; numeric-convertible: {valid}/{total}.\nExamples: {sample}\nNote: verify endpoint identity, assay, units, qualifiers and logarithmic scale. Numeric identifiers are not biological activity values.")
            endpoint_combo.currentIndexChanged.connect(update_endpoint_preview)
            update_endpoint_preview()
            el.addWidget(QLabel('All imported columns are shown, including non-numeric and unrecognized columns. Selecting a non-numeric column will produce a clear validation message rather than silently substituting another column.'))
            tabs.addTab(endpoint_tab,'1 · Input CSV columns')

            # Tab 2: descriptor X variables are selected only from calculated descriptors.
            descriptor_tab=QWidget(); dl=QVBoxLayout(descriptor_tab)
            dl.addWidget(QLabel(f'CALCULATED DESCRIPTORS · Select molecular descriptors (X variables) · {numeric_desc.shape[1]} available'))
            search_box=QLineEdit(); search_box.setPlaceholderText('Search calculated descriptor names…'); dl.addWidget(search_box)
            descriptor_list=QListWidget(); dl.addWidget(descriptor_list,1)
            for descriptor in numeric_desc.columns:
                item=QListWidgetItem(str(descriptor)); item.setFlags(item.flags() | Qt.ItemIsUserCheckable); item.setCheckState(Qt.Unchecked); descriptor_list.addItem(item)
            search_box.textChanged.connect(lambda term: [descriptor_list.item(i).setHidden(term.lower() not in descriptor_list.item(i).text().lower()) for i in range(descriptor_list.count())])
            da=QHBoxLayout(); all_desc=QPushButton('Select all'); no_desc=QPushButton('Clear all')
            all_desc.clicked.connect(lambda: [descriptor_list.item(i).setCheckState(Qt.Checked) for i in range(descriptor_list.count())])
            no_desc.clicked.connect(lambda: [descriptor_list.item(i).setCheckState(Qt.Unchecked) for i in range(descriptor_list.count())])
            da.addWidget(all_desc); da.addWidget(no_desc); dl.addLayout(da)
            dl.addWidget(QLabel('Choose descriptors deliberately. Avoid using every descriptor when the training-set size is small; remove redundant or highly collinear variables based on scientific reasoning and diagnostics.'))
            tabs.addTab(descriptor_tab,'2 · Calculated descriptors')

            # Separate method-specific guidance/configuration; common data partitioning
            # is shared so MLR and PLS are compared on exactly the same compounds.
            mlr_tab=QWidget(); ml=QVBoxLayout(mlr_tab)
            ml.addWidget(QLabel('MULTIPLE LINEAR REGRESSION (MLR) · Ordinary least squares'))
            ml.addWidget(QLabel('MLR is an independent ordinary-least-squares model: it estimates an intercept and one coefficient per selected descriptor by minimizing the residual sum of squares. It is sensitive to multicollinearity and descriptor-to-sample ratio. Its own outputs include coefficient uncertainty, significance tests, ANOVA, VIF, residual diagnostics and influence statistics.'))
            ml.addWidget(QLabel('MLR uses the selected descriptor set as entered after training-fold imputation and standardization. The software will warn or stop when the design is not estimable; it will not silently delete descriptors.'))
            tabs.addTab(mlr_tab,'3 · MLR workflow')

            pls_tab=QWidget(); pl=QVBoxLayout(pls_tab)
            pl.addWidget(QLabel('PARTIAL LEAST SQUARES (PLS) · Latent-variable regression'))
            pl.addWidget(QLabel('PLS is a separate latent-variable regression method, not another form of MLR. It constructs components from the descriptor matrix while considering their relationship with the activity endpoint. Its component count is selected using cross-validation within the training partition only. PLS has its own coefficients, X/Y variance information, score/loading plots and VIP scores; MLR-specific p-values and OLS diagnostics are not transferred to PLS.'))
            pls_row=QHBoxLayout(); pls_row.addWidget(QLabel('Maximum components to evaluate'))
            comp_spin=QSpinBox(); comp_spin.setRange(1,30); comp_spin.setValue(10); pls_row.addWidget(comp_spin); pls_row.addStretch(); pl.addLayout(pls_row)
            tabs.addTab(pls_tab,'4 · PLS workflow')

            validation_tab=QWidget(); vl=QVBoxLayout(validation_tab)
            vl.addWidget(QLabel('SHARED VALIDATION DESIGN · Same scaffold holdout and grouped folds for a fair MLR-versus-PLS comparison'))
            grid=QGridLayout(); grid.addWidget(QLabel('Training-set scaffold-grouped CV folds'),0,0)
            cv_spin=QSpinBox(); cv_spin.setRange(2,10); cv_spin.setValue(5); grid.addWidget(cv_spin,0,1)
            grid.addWidget(QLabel('Y-randomization permutations'),1,0)
            perm_spin=QSpinBox(); perm_spin.setRange(0,1000); perm_spin.setSingleStep(25); perm_spin.setValue(100); grid.addWidget(perm_spin,1,1)
            vl.addLayout(grid)
            vl.addWidget(QLabel('The held-out scaffold subset is internal validation, not an independently collected external test set. Y-randomization is a diagnostic and does not replace external validation.'))
            tabs.addTab(validation_tab,'5 · Validation')

            buttons=QHBoxLayout(); cancelb=QPushButton('Cancel'); runb=QPushButton('Run MLR + PLS QSAR'); runb.setDefault(True); buttons.addWidget(cancelb); buttons.addWidget(runb); root.addLayout(buttons)
            # Capture the exact selected source-column key at the instant Run is
            # pressed. This avoids a stale/default combo value being read after the
            # tabbed dialog has closed and makes the chosen endpoint auditable.
            run_snapshot={}
            def capture_qsar_selection():
                run_snapshot['endpoint_column']=str(endpoint_combo.currentData() or '')
                run_snapshot['cv_folds']=int(cv_spin.value())
                run_snapshot['pls_components']=int(comp_spin.value())
                run_snapshot['permutations']=int(perm_spin.value())
                run_snapshot['chosen']=[descriptor_list.item(i).text() for i in range(descriptor_list.count()) if descriptor_list.item(i).checkState()==Qt.Checked]
                dlg.accept()
            runb.clicked.connect(capture_qsar_selection); cancelb.clicked.connect(dlg.reject)
            if dlg.exec()!=QDialog.Accepted:return

            # All Qt values were snapshotted synchronously before dialog teardown.
            endpoint_column=run_snapshot.get('endpoint_column','')
            cv_folds=run_snapshot.get('cv_folds',5)
            pls_components=run_snapshot.get('pls_components',10)
            permutations=run_snapshot.get('permutations',100)
            chosen=run_snapshot.get('chosen',[])

            if not endpoint_column:
                QMessageBox.warning(self,'Activity endpoint required','Select an activity column from the Input CSV columns tab.'); return
            values=pd.to_numeric(input_frame[endpoint_column],errors='coerce').replace([float('inf'),float('-inf')],float('nan'))
            if values.isna().any():
                bad=(values.isna()).sum()
                examples=input_frame.loc[values.isna(),endpoint_column].head(5).tolist()
                QMessageBox.warning(self,'Selected input column is not a complete numeric endpoint',
                    f'Column: {endpoint_column}\nNumeric/missing or non-finite values: {bad} of {len(values)}\nExamples: {examples}\n\nClean this column or select the correct activity column. No automatic replacement will be made.')
                return
            if len(chosen)<2:
                QMessageBox.warning(self,'Descriptors required','Select at least two calculated molecular descriptors in the Calculated descriptors tab.'); return
            if numeric_desc.empty:
                QMessageBox.warning(self,'Descriptors unavailable','Calculate molecular descriptors first, then reopen the QSAR workbench.'); return
            desc_frame=numeric_desc[chosen].copy()
            output_dir=str(Path.home()/'Documents'/'InSilicoPulse ChemAnalyzer'/'QSAR_Results'/datetime.now().strftime('%Y%m%d_%H%M%S'))
            activity_values=values.astype(float).tolist()
            # Immutable local snapshots are passed to the worker; no GUI object is captured.
            fn=lambda progress_callback=None, sm=tuple(smiles), yy=tuple(activity_values), ii=tuple(ids), xx=desc_frame.copy(), out=output_dir, folds=cv_folds, comps=pls_components, perms=permutations: run_publication_qsar(
                list(sm),list(yy),list(ii),xx,selected_models=['MLR','PLS'],feature_mode='descriptors',
                cv_folds=folds,pls_max_components=comps,y_randomization_iterations=perms,output_dir=out,progress_callback=progress_callback)
        elif action in {'tsne','umap'}:
            numeric=self.results.select_dtypes(include='number')
            if numeric.shape[1]<1: QMessageBox.warning(self,'No descriptors','No numeric descriptor columns available.'); return
            fn=lambda: descriptor_embedding(self.results,list(numeric.columns),method=action.upper())
        elif action=='conformers':
            choices=[f'{r.molecule_id}  ·  {r.smiles[:55]}' for r in self.records]
            selected,ok=QInputDialog.getItem(self,'Conformer ensemble','Select molecule:',choices,0,False)
            if not ok:return
            rec=self.records[choices.index(selected)]
            count,ok=QInputDialog.getInt(self,'Conformer ensemble','Number of conformers to request:',30,1,200)
            if not ok:return
            fn=lambda: conformer_ensemble(rec.smiles,n_conformers=count)
        else:
            path,_=QFileDialog.getSaveFileName(self,'Save research report','InSilicoPulse_Research_Report.pdf','PDF (*.pdf)')
            if not path:return
            if not path.lower().endswith('.pdf'):path+='.pdf'
            sections={'Dataset':{'Molecules':len(self.records),'Application version':APP_VERSION},'Descriptor results':self.results if self.results is not None else 'No descriptor matrix available.','Latest cheminformatics analysis':self.last_chem_analysis if self.last_chem_analysis is not None else 'No additional analysis has been run.'}
            fn=lambda: (generate_research_pdf(path,'InSilicoPulse ChemAnalyzer — Research Analysis Report',sections),path)[1]
        self.chem_result_status.setText('◌  Running '+action.upper()+' in background. The interface remains available…')
        for b in (self.chem_qsar_btn,self.chem_tsne_btn,self.chem_umap_btn,self.chem_conformer_btn,self.chem_report_btn): b.setEnabled(False)
        self.progress.show(); self.progress_text.show(); self.progress.setValue(0)
        if action=='qsar':
            self.progress.setRange(0,100); self.progress_text.setText('0%'); self.job_label.setText('Preparing MLR / PLS model workflow…')
        else:
            self.progress.setRange(0,0); self.progress_text.setText('Working'); self.job_label.setText(f'{action.upper()} running in background…')
        self.status_label.setText('Analysis running')
        self.analysis_worker=AnalysisWorker(fn,self,with_progress=(action=='qsar'))
        self.analysis_worker.progress.connect(self.on_analysis_progress)
        self.analysis_worker.completed.connect(lambda result,a=action:self._research_analysis_complete(a,result)); self.analysis_worker.failed.connect(self._research_analysis_failed); self.analysis_worker.finished.connect(self._research_worker_finished); self.analysis_worker.start()

    def on_analysis_progress(self,pct,message):
        self.progress.setRange(0,100); self.progress.setValue(pct); self.progress_text.setText(f'{pct}%')
        self.job_label.setText(message); self.status_label.setText('Analysis running')

    def _research_worker_finished(self):
        self.progress.hide(); self.progress_text.hide(); self.progress.setRange(0,100); self.progress.setValue(0); self.status_label.setText('Ready')
        for b in (self.chem_qsar_btn,self.chem_tsne_btn,self.chem_umap_btn,self.chem_conformer_btn,self.chem_report_btn): b.setEnabled(True)
        if self.analysis_worker:
            self.analysis_worker.deleteLater(); self.analysis_worker=None

    def _research_analysis_failed(self, message):
        self.progress.hide(); self.progress_text.hide(); self.progress.setRange(0,100); self.status_label.setText('Analysis failed')
        self.chem_result_status.setText('Analysis failed: '+message)
        QMessageBox.critical(self,'Research analysis failed',message)

    def _research_analysis_complete(self, action, result):
        if action=='qsar':
            df=result['predictions']; comparison=result['comparison']; meta=result['metrics']
            self.chem_result_status.setText(f"QSAR comparison completed for {len(meta['models'])} models using {meta['feature_mode']}. Scaffold holdout: {meta['split']['train_n']} training / {meta['split']['test_n']} test compounds; CV folds={meta['cv_folds']}. Internal validation only, not external validation. Results: {result['output_directory']}")
            self.last_qsar_result=result
            self.chem_table.setModel(DataFrameModel(df,self.chem_table)); self.chem_table.resizeColumnsToContents()
            summary_path=Path(result['output_directory'])/'QSAR_Model_Comparison_and_Equations.txt'
            lines=['InSilicoPulse ChemAnalyzer · QSAR results','',f"Feature source: {meta['feature_mode']}",f"Split: {meta['split']}",'', 'MODEL COMPARISON',comparison.to_string(index=False),'','EQUATIONS / INTERPRETATION']
            for model_name,info in result['equations'].items():
                lines.extend([f'\n{model_name}: {info.get("type")}',str(info)])
            summary_path.write_text('\n'.join(lines),encoding='utf-8')
            self.show_qsar_results(result)
        elif action in {'tsne','umap'}:
            df,meta=result
            if 'Molecule ID' in self.results: df.insert(0,'Molecule ID',self.results['Molecule ID'].astype(str).values)
            else: df.insert(0,'Molecule ID',[r.molecule_id for r in self.records[:len(df)]])
            self.chem_result_status.setText(f"{meta['method']} embedding completed. Exploratory visualization only; preprocessing: {meta['preprocessing']}.")
        elif action=='conformers':
            df=result; summary=df.attrs.get('summary',{}); ensemble_mol=df.attrs.get('molecule')
            self.chem_result_status.setText(f"Conformer ensemble: {summary.get('embedded')} embedded; {summary.get('retained')} retained within energy window. Force-field energies are approximate, not binding free energies.")
            if ensemble_mol is not None:
                sdf_path,_=QFileDialog.getSaveFileName(self,'Export retained conformers as SDF','Conformer_ensemble.sdf','SDF (*.sdf)')
                if sdf_path:
                    if not sdf_path.lower().endswith('.sdf'): sdf_path+='.sdf'
                    writer=Chem.SDWriter(sdf_path)
                    try:
                        for _,row in df.iterrows():
                            ensemble_mol.SetProp('Conformer_ID',str(int(row['Conformer_ID'])))
                            ensemble_mol.SetProp('Energy_kcal_mol',str(row['Energy_kcal_mol']))
                            ensemble_mol.SetProp('Relative_Energy_kcal_mol',str(row['Relative_Energy_kcal_mol']))
                            writer.write(ensemble_mol,confId=int(row['Conformer_ID']))
                    finally: writer.close()
                    self.statusBar().showMessage('Conformer ensemble SDF exported: '+sdf_path,8000)
        else:
            self.chem_result_status.setText('Publication-style PDF research report saved: '+str(result))
            self.statusBar().showMessage('Research report exported.',6000); return
        self.last_chem_analysis=df.copy(); self.chem_table.setModel(DataFrameModel(df,self.chem_table)); self.chem_table.resizeColumnsToContents(); self.result_tabs.setCurrentWidget(self.chem_page)

    def show_qsar_results(self, result):
        """Unified QSAR Results Studio: comparison, predictions, equations and one aligned plot gallery."""
        import shutil
        dlg=QDialog(self); dlg.setWindowTitle('InSilicoPulse · QSAR Results Studio'); dlg.setSizeGripEnabled(True); fit_window_to_available_screen(dlg,0.94,0.90,1180,820,760,520)
        root=QVBoxLayout(dlg); head=QLabel('QSAR model comparison and prediction results'); head.setObjectName('Hero'); root.addWidget(head)
        meta=result['metrics']; note=QLabel(f"{meta['feature_mode']}  ·  {meta['split']['train_n']} training / {meta['split']['test_n']} test  ·  {meta['cv_folds']}-fold training CV  ·  Internal validation only")
        note.setWordWrap(True); note.setObjectName('Muted'); root.addWidget(note)
        tabs=QTabWidget(); root.addWidget(tabs,1)
        comparison=QTableView(); comparison.setModel(DataFrameModel(result['comparison'],comparison)); comparison.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents); tabs.addTab(comparison,'Model comparison')
        # Full statistical metrics are shown for resubstitution training, grouped-CV training OOF, and scaffold holdout.
        set_metrics=result.get('set_metrics')
        if set_metrics is not None:
            metrics_view=QTableView(); metrics_view.setModel(DataFrameModel(set_metrics,metrics_view)); metrics_view.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents); metrics_view.horizontalHeader().setStretchLastSection(True); tabs.addTab(metrics_view,'Training + test statistics')
        guide=result.get('metric_guide')
        if guide is not None:
            guide_view=QTableView(); guide_view.setModel(DataFrameModel(guide,guide_view)); guide_view.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents); guide_view.horizontalHeader().setStretchLastSection(True); tabs.addTab(guide_view,'Metric guide + thresholds')
        predictions=QTableView(); predictions.setModel(DataFrameModel(result['predictions'],predictions)); predictions.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive); predictions.horizontalHeader().setStretchLastSection(True); tabs.addTab(predictions,'All training + test predictions')
        # Present equations in the original, unstandardized descriptor units.
        eq_tabs=QTabWidget()
        equation_strings={}
        for model_key, tab_title in (('MLR','MLR equation'),('PLS','PLS equation')):
            info=result['equations'].get(model_key,{})
            coeffs=info.get('original_descriptor_unit_coefficients') or info.get('coefficients',{})
            intercept=info.get('original_descriptor_unit_intercept',info.get('intercept',0.0))
            terms=[]
            for descriptor, coefficient in coeffs.items():
                value=float(coefficient)
                sign=' + ' if value >= 0 else ' - '
                terms.append(f"{sign}{abs(value):.8g} × {descriptor}")
            formula=f"Predicted activity = {float(intercept):.8g}" + ''.join(terms)
            equation_strings[model_key]=formula
            page=QWidget(); layout=QVBoxLayout(page)
            caption=QLabel(f"{model_key} · Equation using original descriptor units"); caption.setObjectName('Hero'); layout.addWidget(caption)
            formula_box=QTextEdit(); formula_box.setReadOnly(True); formula_box.setLineWrapMode(QTextEdit.WidgetWidth)
            formula_box.setPlainText(formula); formula_box.setMinimumHeight(100); layout.addWidget(formula_box)
            copy_equation=QPushButton('Copy equation')
            copy_equation.clicked.connect(lambda checked=False, text_value=formula: QApplication.clipboard().setText(text_value))
            layout.addWidget(copy_equation,0,Qt.AlignLeft)
            note_label=QLabel('Use the original descriptor values in this equation. Missing descriptor values are handled using the training-set median imputation used by the fitted model. Coefficients are shown at high precision; avoid rounding them before prediction.')
            note_label.setWordWrap(True); note_label.setObjectName('Muted'); layout.addWidget(note_label)
            coefficient_rows=[{'Descriptor':name,'Coefficient (original units)':float(value),'Direction':'Positive' if float(value)>=0 else 'Negative'} for name,value in coeffs.items()]
            coefficient_rows.insert(0,{'Descriptor':'Intercept','Coefficient (original units)':float(intercept),'Direction':'Constant'})
            coefficient_view=QTableView(); coefficient_view.setModel(DataFrameModel(pd.DataFrame(coefficient_rows),coefficient_view))
            coefficient_view.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents); coefficient_view.horizontalHeader().setStretchLastSection(True)
            layout.addWidget(coefficient_view,1)
            eq_tabs.addTab(page,tab_title)
        tabs.addTab(eq_tabs,'QSAR equations')
        for model_key, tab_title in (('MLR','MLR · OLS analysis'),('PLS','PLS · latent-variable analysis')):
            model_text=QTextEdit(); model_text.setReadOnly(True)
            info=result['equations'].get(model_key,{})
            model_lines=[f"{model_key} — {info.get('type','')}",'\nOriginal-unit equation:',equation_strings.get(model_key,''),'\nFull model metadata:',json.dumps(info,indent=2)]
            if model_key=='MLR':
                model_lines.extend(['\nMLR diagnostics',json.dumps(result.get('diagnostics',{}).get('MLR',{}),indent=2),
                                    '\nDescriptor multicollinearity',json.dumps(result.get('diagnostics',{}).get('multicollinearity',{}),indent=2)])
            else:
                model_lines.extend(['\nPLS component-selection cross-validation',json.dumps(meta.get('pls_component_search',[]),indent=2),
                                    f"\nSelected latent components: {meta.get('pls_selected_components')}"])
            model_text.setPlainText('\n'.join(model_lines)); tabs.addTab(model_text,tab_title)
        combined=QTextEdit(); combined.setReadOnly(True)
        combined.setPlainText('\n\n'.join([f"{name} EQUATION\n{formula}" for name,formula in equation_strings.items()]+['VALIDATION NOTES',meta['validation_statement'],meta['model_selection_rule'],'Y-randomization\n'+json.dumps(meta.get('y_randomization',{}),indent=2),'Applicability domain\n'+json.dumps(meta.get('applicability_domain',{}),indent=2)]))
        tabs.addTab(combined,'Combined interpretation')
        scroll=QScrollArea(); scroll.setWidgetResizable(True); gallery=QWidget(); gl=QVBoxLayout(gallery); gl.setContentsMargins(12,12,12,12); gl.setSpacing(12)
        pngs=[x for x in result['plot_files'] if x.lower().endswith('.png')]
        for path in pngs:
            card=QFrame(); card.setObjectName('Panel'); row=QHBoxLayout(card); preview=QLabel(); pix=QPixmap(path)
            preview.setPixmap(pix.scaled(390,280,Qt.KeepAspectRatio,Qt.SmoothTransformation)); preview.setMinimumSize(300,220); row.addWidget(preview)
            info=QVBoxLayout(); title=QLabel(Path(path).name); title.setWordWrap(True); info.addWidget(title); info.addStretch()
            actions=QHBoxLayout(); copyb=QPushButton('Copy graph'); saveb=QPushButton('Download graph')
            copyb.clicked.connect(lambda checked=False,p=path: QApplication.clipboard().setPixmap(QPixmap(p)))
            def save_plot(checked=False, source=path):
                target,_=QFileDialog.getSaveFileName(dlg,'Save individual QSAR plot',Path(source).name,'PNG image (*.png)')
                if target:
                    if not target.lower().endswith('.png'): target+='.png'
                    shutil.copy2(source,target)
            saveb.clicked.connect(save_plot); actions.addWidget(copyb); actions.addWidget(saveb); info.addLayout(actions); row.addLayout(info,1); gl.addWidget(card)
        gl.addStretch(); scroll.setWidget(gallery); tabs.addTab(scroll,f'Plot gallery ({len(pngs)})')
        footer=QHBoxLayout(); folder=QPushButton('Open output folder'); close=QPushButton('Close')
        folder.clicked.connect(lambda: os.startfile(result['output_directory']) if hasattr(os,'startfile') else None); close.clicked.connect(dlg.accept)
        footer.addWidget(folder); footer.addStretch(); footer.addWidget(close); root.addLayout(footer)
        dlg.exec()

    def _recovery_file(self):
        folder=Path.home()/'Documents'/'InSilicoPulse ChemAnalyzer'/'Recovery'
        folder.mkdir(parents=True,exist_ok=True)
        return folder/'recovery_session.json'

    def _write_recovery_snapshot(self):
        if not self.records:return
        try:
            payload={'format':'InSilicoPulse ChemAnalyzer Recovery','version':APP_VERSION,'saved_at':datetime.now().isoformat(),
                     'records':[{'id':r.molecule_id,'smiles':r.smiles,'metadata':json.loads(pd.Series(r.metadata or {}).to_json())} for r in self.records],
                     'settings':{'engines':[k for k,v in self.engine_boxes.items() if v.isChecked()],
                                 'rdkit':self.selected_descriptors('RDKit'),'mordred':self.selected_descriptors('Mordred'),
                                 'padel':self.selected_descriptors('PaDEL-Descriptor'),'fingerprints':self.fp_cb.isChecked(),
                                 'three_d':self.three_cb.isChecked()},
                     'results':self.results.to_json(orient='split') if self.results is not None else None,
                     'original_results':self.original_results.to_json(orient='split') if self.original_results is not None else None,
                     'last_analysis':self.last_chem_analysis.to_json(orient='split') if self.last_chem_analysis is not None else None}
            target=self._recovery_file(); temp=target.with_suffix('.tmp')
            if target.exists():
                import shutil
                shutil.copy2(target,target.with_suffix('.previous.json'))
            temp.write_text(json.dumps(payload,ensure_ascii=False),encoding='utf-8'); temp.replace(target)
        except Exception as exc:
            try:(Path.home()/'Documents'/'InSilicoPulse ChemAnalyzer'/'Recovery'/'recovery_error.log').write_text(str(exc),encoding='utf-8')
            except Exception:pass

    def _offer_recovery_snapshot(self):
        path=self._recovery_file()
        if not path.exists():return
        try:
            payload=json.loads(path.read_text(encoding='utf-8'))
            if payload.get('format')!='InSilicoPulse ChemAnalyzer Recovery' or not payload.get('records'):return
            answer=QMessageBox.question(self,'Recover previous research session',f"A recovery snapshot from {payload.get('saved_at','an earlier session')} was found. Restore molecules and saved results?",QMessageBox.Yes|QMessageBox.No,QMessageBox.Yes)
            if answer==QMessageBox.Yes:
                lines='\n'.join(f"{x['id']}\t{x['smiles']}" for x in payload['records'])
                recovered,_=parse_smiles_text(lines)
                for i,rec in enumerate(recovered):
                    if i < len(payload['records']): rec.metadata=payload['records'][i].get('metadata',{}) or {}
                self.set_preview(recovered,[])
                settings=payload.get('settings',{})
                for key,box in self.engine_boxes.items(): box.setChecked(key in settings.get('engines',[]))
                for key,field in [('RDKit','rdkit'),('Mordred','mordred'),('PaDEL-Descriptor','padel')]:
                    chosen=set(settings.get(field,[]))
                    for i in range(self.desc_lists[key].count()):
                        item=self.desc_lists[key].item(i); name=item.data(Qt.UserRole)
                        if name is not None:item.setCheckState(Qt.Checked if name in chosen else Qt.Unchecked)
                self.fp_cb.setChecked(settings.get('fingerprints',True)); self.three_cb.setChecked(settings.get('three_d',False))
                self.results=pd.read_json(io.StringIO(payload['results']),orient='split') if payload.get('results') else None
                self.original_results=pd.read_json(io.StringIO(payload['original_results']),orient='split') if payload.get('original_results') else None
                self.last_chem_analysis=pd.read_json(io.StringIO(payload['last_analysis']),orient='split') if payload.get('last_analysis') else None
                if self.results is not None:self.populate_results(); self.navigate(2)
                self.statusBar().showMessage('Previous research session recovered.',7000)
                try:path.unlink(missing_ok=True)
                except OSError:pass
            elif answer==QMessageBox.No:
                try:path.unlink(missing_ok=True)
                except OSError:pass
        except Exception as exc: self.statusBar().showMessage('Recovery snapshot could not be restored: '+str(exc),8000)

    def about_page(self):
        page=QWidget(); l=QVBoxLayout(page); l.setContentsMargins(0,0,0,0); h=QLabel('Application diagnostics'); h.setObjectName('Hero'); l.addWidget(h)
        box=QGroupBox('Engine availability'); bl=QVBoxLayout(box)
        from src.chem_core import find_padel_jar
        checks=[('RDKit',True),('Mordred Community',self.module_exists('mordred')),('PaDEL JAR',find_padel_jar() is not None),('Java runtime',self.java_exists())]
        version=QLabel(f'{APP_NAME} · Version {APP_DISPLAY_VERSION}'); version.setStyleSheet('font-size:13pt;font-weight:700;color:#42E6F2'); l.addWidget(version)
        build_info=QLabel(f'Build: Windows desktop · Python {sys.version.split()[0]} · Qt {__import__("PySide6").__version__}'); build_info.setObjectName('Muted'); l.addWidget(build_info)
        self.diag_labels={}
        for name,ok in checks:
            x=QLabel(('●  ' if ok else '○  ')+name+('  · Available' if ok else '  · Not detected')); x.setStyleSheet('color:#4BE1A2' if ok else 'color:#F2B66D'); bl.addWidget(x); self.diag_labels[name]=x
        pr=QHBoxLayout(); self.padel_path_label=QLabel(str(find_padel_jar()) if find_padel_jar() else 'PaDEL JAR - Not detected'); self.padel_path_label.setObjectName('Muted'); browse=QPushButton('Browse PaDEL.jar'); browse.clicked.connect(self.browse_padel_jar); pr.addWidget(self.padel_path_label,1); pr.addWidget(browse); bl.addLayout(pr)
        l.addWidget(box); info=QLabel('ChemAnalyzer is an offline desktop application. Descriptor values depend on the selected engine, version, preprocessing, protonation/tautomer state and 3D conformer. Keep these settings with your research records.'); info.setWordWrap(True); info.setObjectName('Muted'); l.addWidget(info); l.addStretch(); return page
    def module_exists(self,name):
        import importlib.util
        try: return importlib.util.find_spec(name) is not None
        except Exception: return False
    def java_exists(self):
        return java_executable() is not None
    def engine_changed(self,*_):
        for key,cb in self.engine_boxes.items():
            if key in self.desc_lists:
                enabled=cb.isChecked() and cb.isEnabled(); self.desc_lists[key].setEnabled(enabled)
                idx=['RDKit','Mordred','PaDEL-Descriptor'].index(key); self.desc_tabs.setTabEnabled(idx,enabled)
        checked=[k for k,v in self.engine_boxes.items() if v.isChecked() and v.isEnabled()]
        if checked and hasattr(self,'desc_tabs'):
            active_key=checked[-1]
            self.ensure_engine_defaults(active_key)
            self.desc_tabs.setCurrentIndex(['RDKit','Mordred','PaDEL-Descriptor'].index(active_key))
        self.desc_count.setText('Active engines: '+(', '.join(checked) if checked else 'none'))
    def ensure_engine_defaults(self,key):
        """If an engine is enabled with no descriptor choices, restore its default selection."""
        lst=self.desc_lists.get(key)
        if lst is None or self.selected_descriptors(key): return
        selectable=[lst.item(i) for i in range(lst.count()) if lst.item(i).data(Qt.UserRole) is not None]
        if key=='PaDEL-Descriptor':
            defaults=[item for item in selectable if item.checkState()==Qt.Checked]
            if defaults: return
        for item in selectable:
            item.setCheckState(Qt.Checked)

    def engine_tab_changed(self,index):
        keys=['RDKit','Mordred','PaDEL-Descriptor']
        if 0<=index<len(keys):
            key=keys[index]
            if key in self.engine_boxes and self.engine_boxes[key].isEnabled() and not self.engine_boxes[key].isChecked(): self.engine_boxes[key].setChecked(True)
    def load_descriptor_lists(self):
        if self.catalog_worker and self.catalog_worker.isRunning(): return
        self.catalog_worker=CatalogWorker(self.three_cb.isChecked()); self.catalog_worker.ready.connect(self.on_catalog_ready); self.catalog_worker.start()
    def on_catalog_ready(self, rd, md, error):
        self.fill_descriptor_list('RDKit',rd)
        self.fill_descriptor_list('Mordred',md)
        if hasattr(self,'_mordred_old_catalog'):
            for i in range(self.desc_lists['Mordred'].count()):
                item=self.desc_lists['Mordred'].item(i); name=item.data(Qt.UserRole)
                if name in self._mordred_old_catalog: item.setCheckState(Qt.Checked if name in self._mordred_old_selected else Qt.Unchecked)
                else: item.setCheckState(Qt.Checked if self.three_cb.isChecked() else Qt.Unchecked)
            del self._mordred_old_catalog; del self._mordred_old_selected
        if error: self.statusBar().showMessage('Descriptor catalog warning: '+error,8000)
        if self.catalog_worker and self.catalog_worker.include_3d != self.three_cb.isChecked(): QTimer.singleShot(0,self.load_descriptor_lists)
    def filter_gallery(self,text):
        q=text.casefold().strip()
        for i in range(self.gallery.count()):
            item=self.gallery.item(i); card=self.gallery.itemWidget(item)
            rec=getattr(card,'rec',None)
            item.setHidden(bool(q) and not (q in rec.molecule_id.casefold() or q in rec.smiles.casefold()))

    def remove_molecule(self,rec):
        self.records=[r for r in self.records if not (r.molecule_id==rec.molecule_id and r.smiles==rec.smiles)]
        self.smiles_edit.blockSignals(True); self.smiles_edit.setPlainText('\n'.join(f'{r.molecule_id}\t{r.smiles}' for r in self.records)); self.smiles_edit.blockSignals(False)
        self.set_preview(self.records,self.input_errors)

    def apply_preset(self,key):
        rd_names=self.selected_descriptors('RDKit')
        all_names=[self.desc_lists['RDKit'].item(i).data(Qt.UserRole) for i in range(self.desc_lists['RDKit'].count()) if self.desc_lists['RDKit'].item(i).data(Qt.UserRole)]
        patterns={'lipinski':['MolWt','MolLogP','NumHDonors','NumHAcceptors'],'veber':['TPSA','NumRotatableBonds'],'admet':['MolWt','MolLogP','TPSA','NumHDonors','NumHAcceptors','NumRotatableBonds','FractionCSP3','HeavyAtomCount'],'shape':['PMI1','PMI2','PMI3','NPR1','NPR2','RadiusOfGyration','Asphericity','Eccentricity','InertialShapeFactor','SpherocityIndex']}
        names=[self.desc_lists['RDKit'].item(i).data(Qt.UserRole) for i in range(self.desc_lists['RDKit'].count())]
        if key=='constitutional': wanted={n for n in names if n and any(x in n.lower() for x in ('heavyatom','numatoms','numbonds','numrings','numhetero','numrotatable','fractioncsp3','numaliphatic','numaromatic'))}
        elif key=='topological': wanted={n for n in names if n and any(x in n.lower() for x in ('chi','kappa','bertz','balaban','hallkier','path','ring','topological','connectivity'))}
        elif key=='all': wanted={n for n in names if n}
        else: wanted=set(patterns.get(key,[]))
        count=0
        for i in range(self.desc_lists['RDKit'].count()):
            item=self.desc_lists['RDKit'].item(i); name=item.data(Qt.UserRole)
            if name is not None:
                item.setCheckState(Qt.Checked if name in wanted else Qt.Unchecked); count+=int(name in wanted)
        self.engine_boxes['RDKit'].setChecked(True); self.desc_tabs.setCurrentIndex(0)
        if key=='shape': self.three_cb.setChecked(True)
        self.statusBar().showMessage(f'Applied {key} preset: {count} matching RDKit descriptors selected.',6000)

    def browse_padel_jar(self):
        path,_=QFileDialog.getOpenFileName(self,'Select PaDEL descriptor JAR','','Java archive (*.jar)')
        if not path:return
        target=application_root()/'tools'/'PaDEL'/'PaDEL-Descriptor.jar'; target.parent.mkdir(parents=True,exist_ok=True)
        try:
            import shutil; shutil.copy2(path,target)
            self.padel_path_label.setText(str(target)); self.engine_boxes['PaDEL-Descriptor'].setEnabled(True)
            self.diag_labels['PaDEL JAR'].setText('●  PaDEL JAR  · Configured'); self.diag_labels['PaDEL JAR'].setStyleSheet('color:#4BE1A2')
            QMessageBox.information(self,'PaDEL configured','The JAR was copied into tools\\PaDEL. Restart ChemAnalyzer if the engine was already open.')
        except Exception as e: QMessageBox.critical(self,'Could not configure PaDEL',str(e))

    def apply_cleaning(self):
        if self.original_results is None:return
        df=self.original_results.copy()
        meta=[c for c in ('Molecule ID','SMILES') if c in df.columns]; desc=[c for c in df.columns if c not in meta]
        if self.drop_nan_cb.isChecked(): desc=[c for c in desc if (df[c].notna() & ~df[c].astype(str).str.contains('CalculationError|Error|^nan$|^none$',case=False,na=False)).any()]
        if self.drop_constant_cb.isChecked(): desc=[c for c in desc if df[c].nunique(dropna=True)>1]
        df=df[meta+desc]
        mode=self.normalize_combo.currentText()
        numeric=df[desc].select_dtypes(include='number').columns.tolist()
        if mode=='Z-score':
            for c in numeric:
                sd=df[c].std(ddof=0); df[c]=(df[c]-df[c].mean())/sd if pd.notna(sd) and sd else 0.0
        elif mode=='Min-Max':
            for c in numeric:
                lo,hi=df[c].min(),df[c].max(); df[c]=(df[c]-lo)/(hi-lo) if pd.notna(hi-lo) and hi!=lo else 0.0
        self.results=df; self._results_ui_loaded=False; self._plots_dirty=True; self.populate_results(); self.result_summary.setText(f'{len(df):,} molecules · {len(desc):,} cleaned descriptor columns')
        self.statusBar().showMessage(f'Cleaning applied: {len(desc)} descriptor columns retained. Original results remain available in session.',7000)

    def refresh_plots(self):
        if self.results is None:return
        try:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            while self.plot_canvas_holder.count():
                item=self.plot_canvas_holder.takeAt(0); w=item.widget()
                if w:w.deleteLater()
            fig=Figure(figsize=(10,6),tight_layout=True); ax=fig.subplots(2,2)
            plot_frame=self.results.iloc[:10000] if len(self.results)>10000 else self.results
            for axis,name in zip([ax[0,0],ax[0,1],ax[1,0]],['MolWt','MolLogP','TPSA']):
                col=next((c for c in self.results.columns if c.endswith('::'+name) or c==name),None)
                if col and pd.api.types.is_numeric_dtype(self.results[col]): axis.hist(plot_frame[col].dropna(),bins=25); axis.set_title(name)
                else: axis.set_title(name+' (not calculated)')
            numeric=self.results.select_dtypes(include='number').iloc[:10000,:30]
            if numeric.shape[1]>=2:
                corr=numeric.corr(); im=ax[1,1].imshow(corr.values,aspect='auto',vmin=-1,vmax=1); ax[1,1].set_title('Correlation heatmap (first 30 numeric columns)'); ax[1,1].set_xticks(range(len(corr.columns))); ax[1,1].set_xticklabels(corr.columns,rotation=90,fontsize=5); ax[1,1].set_yticks(range(len(corr.columns))); ax[1,1].set_yticklabels(corr.columns,fontsize=5); fig.colorbar(im,ax=ax[1,1],fraction=.046)
            else: ax[1,1].set_title('Correlation heatmap (need ≥2 numeric columns)')
            canvas=FigureCanvasQTAgg(fig); self.plot_canvas_holder.addWidget(canvas); canvas.draw(); self.plot_status.setText('Property distributions and descriptor correlations. Heatmap limited to first 30 numeric columns for readability.'); self._plots_dirty=False
        except Exception as e:self.plot_status.setText('Plotting unavailable: '+str(e))

    def save_session(self):
        path,_=QFileDialog.getSaveFileName(self,'Save ChemAnalyzer session','ChemAnalyzer_session.json','ChemAnalyzer session (*.json)')
        if not path:return
        try:
            payload={'format':'InSilicoPulse ChemAnalyzer Session','version':APP_VERSION,'saved_at':datetime.now().isoformat(),'records':[{'id':r.molecule_id,'smiles':r.smiles,'metadata':json.loads(pd.Series(r.metadata or {}).to_json())} for r in self.records], 'settings':{'engines':[k for k,v in self.engine_boxes.items() if v.isChecked()],'rdkit':self.selected_descriptors('RDKit'),'mordred':self.selected_descriptors('Mordred'),'padel':self.selected_descriptors('PaDEL-Descriptor'),'fingerprints':self.fp_cb.isChecked(),'three_d':self.three_cb.isChecked(),'standardize':{'strip_salts':self.strip_salts_cb.isChecked(),'neutralize':self.neutralize_cb.isChecked(),'canonicalize_tautomers':self.tautomer_cb.isChecked()}},'results':self.results.to_json(orient='split') if self.results is not None else None,'original_results':self.original_results.to_json(orient='split') if self.original_results is not None else None}
            Path(path).write_text(json.dumps(payload,ensure_ascii=False),encoding='utf-8'); QMessageBox.information(self,'Session saved',f'Session saved to:\n{path}')
        except Exception as e:QMessageBox.critical(self,'Session save failed',str(e))

    def load_session(self):
        path,_=QFileDialog.getOpenFileName(self,'Load ChemAnalyzer session','','ChemAnalyzer session (*.json)')
        if not path:return
        try:
            payload=json.loads(Path(path).read_text(encoding='utf-8'))
            if payload.get('format')!='InSilicoPulse ChemAnalyzer Session':raise ValueError('This file is not a ChemAnalyzer session.')
            records,errors=parse_smiles_text('\n'.join(f"{x['id']}\t{x['smiles']}" for x in payload.get('records',[])))
            for i,rec in enumerate(records):
                if i < len(payload.get('records',[])): rec.metadata=payload['records'][i].get('metadata',{}) or {}
            self.smiles_edit.blockSignals(True); self.smiles_edit.setPlainText('\n'.join(f'{r.molecule_id}\t{r.smiles}' for r in records)); self.smiles_edit.blockSignals(False); self.set_preview(records,errors)
            st=payload.get('settings',{});
            for k,v in self.engine_boxes.items():v.setChecked(k in st.get('engines',[]))
            for key,field in [('RDKit','rdkit'),('Mordred','mordred'),('PaDEL-Descriptor','padel')]:
                selected=set(st.get(field,[])); lst=self.desc_lists[key]
                for i in range(lst.count()):
                    item=lst.item(i); name=item.data(Qt.UserRole)
                    if name is not None:item.setCheckState(Qt.Checked if name in selected else Qt.Unchecked)
            self.fp_cb.setChecked(st.get('fingerprints',True)); self.three_cb.setChecked(st.get('three_d',False)); opts=st.get('standardize',{})
            self.strip_salts_cb.setChecked(opts.get('strip_salts',False)); self.neutralize_cb.setChecked(opts.get('neutralize',False)); self.tautomer_cb.setChecked(opts.get('canonicalize_tautomers',False))
            self.original_results=pd.read_json(io.StringIO(payload['original_results']),orient='split') if payload.get('original_results') else None
            self.results=pd.read_json(io.StringIO(payload['results']),orient='split') if payload.get('results') else None
            if self.results is not None:
                for b in (self.export_csv,self.export_xlsx,self.export_pdf,self.export_html,self.export_sdf):b.setEnabled(True)
                self.populate_results(); self.navigate(2)
            QMessageBox.information(self,'Session loaded','Molecules, calculation settings and saved results were restored. A completed calculation does not need to be repeated.')
        except Exception as e:QMessageBox.critical(self,'Session load failed',str(e))

    def schedule_preview(self):
        self.preview_timer.start()
    def reload_mordred_catalog(self, enabled):
        lst=self.desc_lists['Mordred']
        self._mordred_old_catalog={lst.item(i).data(Qt.UserRole) for i in range(lst.count()) if lst.item(i).data(Qt.UserRole) is not None}
        self._mordred_old_selected={lst.item(i).data(Qt.UserRole) for i in range(lst.count()) if lst.item(i).data(Qt.UserRole) is not None and lst.item(i).checkState()==Qt.Checked}
        self.load_descriptor_lists()
    def fill_padel_descriptor_list(self):
        lst=self.desc_lists['PaDEL-Descriptor']; lst.clear(); current_group=None
        try: entries=padel_descriptor_catalog()
        except Exception: entries=[]
        for group,name,default_enabled in entries:
            if group!=current_group:
                heading=QListWidgetItem(f'──── {group} ────'); heading.setFlags(Qt.ItemIsEnabled); heading.setForeground(QColor('#48D9E7')); lst.addItem(heading); current_group=group
            item=QListWidgetItem(name); item.setData(Qt.UserRole,name); item.setFlags(item.flags()|Qt.ItemIsUserCheckable); item.setCheckState(Qt.Checked if default_enabled else Qt.Unchecked); lst.addItem(item)
        self.desc_count.setText(f'{len(entries):,} PaDEL descriptor modules')
    def fill_descriptor_list(self,key,names):
        lst=self.desc_lists[key]; lst.clear()
        for name in names:
            item=QListWidgetItem(name); item.setData(Qt.UserRole,name); item.setToolTip(f'{name}\nCategory: {self.descriptor_category_for(name)}\nEngine: {key}'); item.setFlags(item.flags()|Qt.ItemIsUserCheckable); item.setCheckState(Qt.Checked); lst.addItem(item)
        self.desc_count.setText(f'{len(names):,} available in catalog')
    def set_all_descriptors(self,key,state):
        lst=self.desc_lists[key]
        for i in range(lst.count()):
            if lst.item(i).data(Qt.UserRole) is not None: lst.item(i).setCheckState(Qt.Checked if state else Qt.Unchecked)
    def descriptor_category_for(self,name):
        n=str(name).lower()
        if any(x in n for x in ('pmi','npr','radiusofgyration','asphericity','eccentricity','spherocity','inertialshapefactor','3d')): return '3D / Shape'
        if any(x in n for x in ('donor','acceptor','hbd','hba','hydrogen')): return 'Hydrogen bonding'
        if any(x in n for x in ('mw','weight','logp','tpsa','solubility','refractivity','mr','fractioncsp3')): return 'Physicochemical'
        if any(x in n for x in ('charge','estate','electro','polariz','dipole')): return 'Electronic'
        if any(x in n for x in ('ring','path','chi','kappa','bertz','balaban','topo','connectivity','shape')): return 'Topological'
        if any(x in n for x in ('atom','bond','heavyatom','heteroatom','rotatable','fractioncsp3','valence')): return 'Constitutional'
        return 'Other'

    def filter_descriptors(self,*_):
        query=self.desc_search.text().casefold().strip(); category=self.desc_category.currentText()
        for key,lst in self.desc_lists.items():
            for i in range(lst.count()):
                item=lst.item(i); name=item.data(Qt.UserRole)
                if not name: continue
                cat=self.descriptor_category_for(name)
                item.setHidden(bool(query) and query not in str(name).casefold() or category!='All categories' and cat!=category)

    def update_descriptor_summary(self,*_):
        if not hasattr(self,'desc_count'): return
        key=['RDKit','Mordred','PaDEL-Descriptor'][self.desc_tabs.currentIndex()]
        lst=self.desc_lists[key]; total=sum(1 for i in range(lst.count()) if lst.item(i).data(Qt.UserRole) is not None)
        selected=len(self.selected_descriptors(key))
        self.desc_count.setText(f'{selected:,} selected / {total:,} available · {key}')

    def descriptor_definition(self,key,name):
        if key=='RDKit':
            try:
                from rdkit.Chem import Descriptors
                fn=dict(Descriptors.descList).get(name)
                if fn and fn.__doc__: return ' '.join(fn.__doc__.split())
            except Exception: pass
        return 'Definition not supplied by the installed engine catalogue; consult the engine documentation.'

    def show_descriptor_detail(self,item):
        name=item.data(Qt.UserRole)
        if not name:return
        key=self.desc_tabs.tabText(self.desc_tabs.currentIndex()); category=self.descriptor_category_for(name)
        definition=self.descriptor_definition(key,name)
        self.descriptor_detail.setText(f'<b>{name}</b>  ·  {category}<br>Engine: {key}  ·  Unit: engine-defined / verify in engine documentation<br>{definition}')

    def save_descriptor_set(self):
        path,_=QFileDialog.getSaveFileName(self,'Save custom descriptor selection','Custom_descriptor_set.json','JSON (*.json)')
        if not path:return
        payload={'format':'InSilicoPulse Descriptor Set','version':1,'engines':{k:self.selected_descriptors(k) for k in self.desc_lists}}
        try: Path(path).write_text(json.dumps(payload,indent=2),encoding='utf-8'); self.statusBar().showMessage('Custom descriptor selection saved.',5000)
        except Exception as e: QMessageBox.critical(self,'Save failed',str(e))

    def load_descriptor_set(self):
        path,_=QFileDialog.getOpenFileName(self,'Load custom descriptor selection','','JSON (*.json)')
        if not path:return
        try:
            payload=json.loads(Path(path).read_text(encoding='utf-8'))
            if payload.get('format')!='InSilicoPulse Descriptor Set': raise ValueError('Unsupported descriptor-set file.')
            for key,lst in self.desc_lists.items():
                chosen=set(payload.get('engines',{}).get(key,[]))
                for i in range(lst.count()):
                    item=lst.item(i); name=item.data(Qt.UserRole)
                    if name is not None:item.setCheckState(Qt.Checked if name in chosen else Qt.Unchecked)
            self.statusBar().showMessage('Custom descriptor selection loaded.',5000)
        except Exception as e: QMessageBox.critical(self,'Load failed',str(e))

    def export_descriptor_catalogue(self):
        path,_=QFileDialog.getSaveFileName(self,'Export descriptor catalogue','Descriptor_catalogue.csv','CSV (*.csv)')
        if not path:return
        rows=[]
        for key,lst in self.desc_lists.items():
            for i in range(lst.count()):
                item=lst.item(i); name=item.data(Qt.UserRole)
                if name: rows.append({'Engine':key,'Descriptor':name,'Category':self.descriptor_category_for(name),'Unit hint':'Engine-defined; verify documentation','Selected':item.checkState()==Qt.Checked,'Definition':self.descriptor_definition(key,name)})
        try: pd.DataFrame(rows).to_csv(path,index=False); self.statusBar().showMessage('Descriptor catalogue exported.',5000)
        except Exception as e: QMessageBox.critical(self,'Export failed',str(e))
    def selected_descriptors(self,key):
        lst=self.desc_lists[key]; return [lst.item(i).data(Qt.UserRole) for i in range(lst.count()) if lst.item(i).data(Qt.UserRole) is not None and lst.item(i).checkState()==Qt.Checked]
    def preview_text(self):
        if not hasattr(self,'gallery'): return
        if self.parse_worker and self.parse_worker.isRunning(): self.parse_pending=True; return
        self.molecule_count.setText('Validating…'); self.error_label.setText('Parsing molecular input in background…')
        self.parse_worker=ParseWorker(text=self.smiles_edit.toPlainText()); self.parse_worker.parsed.connect(self.on_parsed); self.parse_worker.start()
    def on_parsed(self, records, errors, message):
        if message: self.error_label.setText('Import/validation error: '+message); self.error_label.setStyleSheet('color:#F2B66D'); return
        # Validate Preview reparses the editable SMILES text. Reattach imported
        # source columns by exact molecule ID + canonical SMILES so validation does
        # not silently erase endpoint/metadata fields.
        for rec in records:
            rec.metadata=dict(self._metadata_by_structure.get((rec.molecule_id,rec.smiles),rec.metadata or {}))
        self.set_preview(records,errors)
        if self.smiles_edit.toPlainText().strip() and not records and not errors: self.error_label.setText('No molecules detected.')
        # If text changed while an earlier parse was running, validate the latest text now.
        if self.parse_pending and self.pending_file is None:
            self.parse_pending=False; self.preview_text()
    def set_preview(self,records,errors):
        for rec in records:
            if rec.metadata: self._metadata_by_structure[(rec.molecule_id,rec.smiles)]=dict(rec.metadata)
        self.records=records; self.input_errors=errors; self.molecule_count.setText(f'{len(records):,} molecules'); self.gallery_count.setText(f'{len(records):,} structures')
        self.gallery.clear(); self.gallery_shown=0; self.load_more_gallery()
        if errors: self.error_label.setText(f'{len(errors)} invalid record(s) skipped. First issue: row {errors[0]["row"]}: {errors[0]["error"]}'); self.error_label.setStyleSheet('color:#F2B66D')
        elif records: self.error_label.setText('All detected molecules passed SMILES validation.'); self.error_label.setStyleSheet('color:#4BE1A2')
        else: self.error_label.setText('No molecules detected. Paste SMILES or import a file.'); self.error_label.setStyleSheet('color:#8EA4C2')
    def load_more_gallery(self):
        end=min(len(self.records),self.gallery_shown+80)
        for rec in self.records[self.gallery_shown:end]:
            item=QListWidgetItem(); item.setSizeHint(QSize(380,112)); self.gallery.addItem(item); card=MoleculeCard(rec); card.double_clicked.connect(self.show_record_structure); card.remove_requested.connect(self.remove_molecule); self.gallery.setItemWidget(item,card)
        self.gallery_shown=end
        if hasattr(self,'gallery_search'): self.filter_gallery(self.gallery_search.text())
    def gallery_scroll(self,value):
        bar=self.gallery.verticalScrollBar()
        if value>=bar.maximum()-180 and self.gallery_shown<len(self.records): self.load_more_gallery()
    def open_file(self):
        path,_=QFileDialog.getOpenFileName(self,'Import molecular file','','Molecular data (*.smi *.smiles *.txt *.csv *.tsv *.xlsx *.sdf *.mol *.mol2);;All files (*.*)')
        if not path:return
        if self.parse_worker and self.parse_worker.isRunning(): QMessageBox.information(self,'Please wait','The current input validation is still running. Please try again in a moment.'); return
        self.pending_file=path; self.molecule_count.setText('Importing…'); self.error_label.setText('Reading and validating file in background…')
        self.parse_worker=ParseWorker(path=path); self.parse_worker.parsed.connect(self.on_file_parsed); self.parse_worker.start()
    def on_file_parsed(self, records, errors, message):
        path=self.pending_file; self.pending_file=None
        if message: QMessageBox.critical(self,'Import failed',message); return
        self._metadata_by_structure={(r.molecule_id,r.smiles):dict(r.metadata or {}) for r in records if r.metadata}
        self._source_columns=list(dict.fromkeys(k for r in records for k in (r.metadata or {}).keys()))
        source_rows=[(r.source_row,r.metadata or {}) for r in records if r.metadata]
        source_rows.extend((int(e.get('row',10**12)),e.get('metadata',{})) for e in errors if e.get('metadata'))
        source_rows.sort(key=lambda item:item[0])
        self._source_table_frame=pd.DataFrame([metadata for _,metadata in source_rows])
        if not self._source_columns and source_rows: self._source_columns=list(source_rows[0][1].keys())
        if hasattr(self,'source_preview_btn'): self.source_preview_btn.setEnabled(bool(self._source_columns))
        self.smiles_edit.blockSignals(True); self.smiles_edit.setPlainText('\n'.join(f'{r.molecule_id}\t{r.smiles}' for r in records)); self.smiles_edit.blockSignals(False)
        self.parse_pending=False; self.set_preview(records,errors)
        self.statusBar().showMessage(f'Imported {len(records)} molecule(s) from {Path(path).name if path else "file"}',6000)
    def open_source_preview(self):
        frame=self._source_table_frame.copy() if not self._source_table_frame.empty else pd.DataFrame([r.metadata or {} for r in self.records])
        if frame.empty or not len(frame.columns):
            QMessageBox.information(self,'No source columns','This input contains molecular structures but no retained tabular metadata. For activity/QSAR work, import CSV/TSV/XLSX with SMILES and activity columns, or an SDF containing property fields.')
            return
        dlg=QDialog(self); dlg.setWindowTitle('Original imported source data'); dlg.setSizeGripEnabled(True); fit_window_to_available_screen(dlg,0.94,0.90,1100,680,720,500)
        layout=QVBoxLayout(dlg); summary=QLabel(f'{len(frame):,} valid molecules · {len(frame.columns):,} original input columns. Original values are retained separately from calculated descriptors.')
        summary.setWordWrap(True); layout.addWidget(summary)
        view=QTableView(); view.setModel(DataFrameModel(frame,view)); view.setAlternatingRowColors(True); view.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive); view.horizontalHeader().setDefaultSectionSize(160); layout.addWidget(view,1)
        close=QPushButton('Close'); close.clicked.connect(dlg.accept); layout.addWidget(close); dlg.exec()

    def clear_input(self):
        self._metadata_by_structure={}; self._source_columns=[]; self._source_table_frame=pd.DataFrame()
        if hasattr(self,'source_preview_btn'): self.source_preview_btn.setEnabled(False)
        self.smiles_edit.clear(); self.set_preview([],[])
    def gallery_menu(self,pos):
        item=self.gallery.itemAt(pos)
        if not item:return
        idx=self.gallery.row(item)
        if idx>=len(self.records):return
        rec=self.records[idx]; menu=QMenu(self); a=menu.addAction('Copy SMILES'); b=menu.addAction('Copy molecule ID'); c=menu.addAction('Copy ID + SMILES'); choice=menu.exec(self.gallery.mapToGlobal(pos))
        if choice==a: QApplication.clipboard().setText(rec.smiles)
        elif choice==b: QApplication.clipboard().setText(rec.molecule_id)
        elif choice==c: QApplication.clipboard().setText(f'{rec.molecule_id}\t{rec.smiles}')
    def show_structure(self,item):
        idx=self.gallery.row(item)
        if idx>=len(self.records):return
        self.show_record_structure(self.records[idx])
    def show_record_structure(self,rec):
        """Open the viewer immediately; build the expensive 3D conformer off the UI thread."""
        dlg=QDialog(self); dlg.setWindowTitle(f'{rec.molecule_id} · Molecular Studio'); dlg.setSizeGripEnabled(True); fit_window_to_available_screen(dlg,0.94,0.90,1180,820,720,520)
        root=QVBoxLayout(dlg); head=QHBoxLayout(); title=QLabel(f'<b>{rec.molecule_id}</b>  ·  Molecular Studio'); title.setStyleSheet('font-size:15pt;color:#F2F7FF'); head.addWidget(title); head.addStretch()
        style=QComboBox(); style.addItems(['Ball and stick','Stick','Space-filling']); head.addWidget(QLabel('3D style')); head.addWidget(style)
        labels=QCheckBox('Atom labels'); labels.setChecked(False); head.addWidget(labels); root.addLayout(head)
        split=QSplitter(Qt.Horizontal); root.addWidget(split,1)
        # Generate a depiction with explicit padding; the graphics view always fits the full image.
        mol2d=Chem.Mol(rec.mol)
        from rdkit.Chem import rdDepictor
        rdDepictor.Compute2DCoords(mol2d)
        drawer=rdMolDraw2D.MolDraw2DCairo(1400,1050)
        opts=drawer.drawOptions(); opts.padding=0.12; opts.clearBackground=True; opts.setBackgroundColour((0.975,0.982,0.992,1.0)); opts.bondLineWidth=2.2
        drawer.DrawMolecule(mol2d); drawer.FinishDrawing()
        qpix=QPixmap(); qpix.loadFromData(drawer.GetDrawingText(),'PNG')
        two=QWidget(); tl=QVBoxLayout(two); two_head=QLabel('2D STRUCTURE  ·  Standard chemical depiction'); two_head.setStyleSheet('font-weight:700;color:#48DCEB;padding:5px'); tl.addWidget(two_head)
        view2d=ZoomGraphicsView(qpix); view2d.setMinimumSize(300,300); tl.addWidget(view2d,1)
        fit2d=QPushButton('Fit 2D'); fit2d.clicked.connect(view2d.fit_structure); tl.addWidget(fit2d,0,Qt.AlignRight)
        split.addWidget(two)
        three=QWidget(); vl=QVBoxLayout(three); three_head=QLabel('INTERACTIVE 3D  ·  Rotate / zoom / pan'); three_head.setStyleSheet('font-weight:700;color:#48DCEB;padding:5px'); vl.addWidget(three_head)
        loading=QLabel('Preparing 3D conformer in the background…'); loading.setAlignment(Qt.AlignCenter); loading.setObjectName('Muted'); vl.addWidget(loading,1)
        split.addWidget(three); split.setSizes([560,620]); split.setChildrenCollapsible(False)
        smi=QLineEdit(rec.smiles); smi.setReadOnly(True); smi.setToolTip(rec.smiles); root.addWidget(smi)
        buttons=QHBoxLayout(); copy_smi=QPushButton('Copy SMILES'); copy_smi.clicked.connect(lambda:QApplication.clipboard().setText(rec.smiles)); buttons.addWidget(copy_smi)
        copy_img=QPushButton('Copy 2D Structure'); copy_img.clicked.connect(lambda:QApplication.clipboard().setPixmap(qpix)); buttons.addWidget(copy_img)
        save_png=QPushButton('Save 2D PNG'); save_png.clicked.connect(lambda:self.save_structure_png(qpix,rec.molecule_id)); buttons.addWidget(save_png)
        save3d=QPushButton('Save 3D PNG'); save3d.setEnabled(False); buttons.addWidget(save3d)
        buttons.addStretch(); close=QPushButton('Close'); close.clicked.connect(dlg.accept); buttons.addWidget(close); root.addLayout(buttons)
        worker=ConformerWorker(rec.smiles); worker.setParent(self); self._viewer_workers.append(worker); worker.finished.connect(lambda w=worker: self._viewer_workers.remove(w) if w in self._viewer_workers else None); worker.finished.connect(worker.deleteLater)
        def install_3d(payload,error):
            if dlg.isHidden(): return
            if error or payload is None:
                loading.setText('3D view could not be generated: '+(error or 'Unknown error')); return
            try:
                from matplotlib.figure import Figure
                from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
                from matplotlib.backends.backend_qtagg import NavigationToolbar2QT
                coords=payload['coords']; elements=payload['elements']; bonds=payload['bonds']
                colors={'C':'#AEB8C4','N':'#3977E8','O':'#E34B4B','S':'#E4C342','P':'#E69B42','F':'#69B96B','Cl':'#36A66A','Br':'#9A5AC4','I':'#7540A5','H':'#E8EDF2'}
                fig=Figure(figsize=(7,5),facecolor='#081321'); ax=fig.add_subplot(111,projection='3d'); ax.set_facecolor('#081321')
                canvas=FigureCanvasQTAgg(fig); toolbar=NavigationToolbar2QT(canvas,three)
                vl.removeWidget(loading); loading.deleteLater(); vl.addWidget(toolbar); vl.addWidget(canvas,1)
                from mpl_toolkits.mplot3d.art3d import Line3DCollection
                bond_segments=[coords[[a,b]] for a,b,_ in bonds]
                def redraw_3d():
                    ax.clear(); ax.set_facecolor('#081321')
                    if style.currentText()!='Space-filling' and bond_segments:
                        ax.add_collection3d(Line3DCollection(bond_segments,colors='#AAB7C7',linewidths=2.0 if style.currentText()=='Ball and stick' else 3.0,alpha=.95))
                    sizes=[{'H':12,'C':42,'N':54,'O':54,'S':64,'P':64,'Cl':60,'Br':68,'I':72}.get(e,48) for e in elements]
                    if style.currentText()=='Space-filling': sizes=[v*3.0 for v in sizes]
                    elif style.currentText()=='Stick': sizes=[max(9,v*.35) for v in sizes]
                    ax.scatter(coords[:,0],coords[:,1],coords[:,2],s=sizes,c=[colors.get(e,'#C7D0DC') for e in elements],edgecolors='#182638',linewidths=.35,depthshade=False)
                    if labels.isChecked():
                        for i,(x,y,z) in enumerate(coords):
                            if elements[i]!='H': ax.text(x,y,z,f'{elements[i]}{i+1}',fontsize=6,color='white')
                    center=coords.mean(axis=0); span=max(float((coords.max(axis=0)-coords.min(axis=0)).max())*.62,1.0)
                    ax.set_xlim(center[0]-span,center[0]+span); ax.set_ylim(center[1]-span,center[1]+span); ax.set_zlim(center[2]-span,center[2]+span)
                    ax.set_box_aspect((1,1,1)); ax.set_axis_off(); canvas.draw_idle()
                style.currentTextChanged.connect(lambda *_:redraw_3d()); labels.stateChanged.connect(lambda *_:redraw_3d())
                # Mouse wheel zoom without requiring toolbar buttons.
                def wheel_zoom(event):
                    if event.inaxes!=ax or event.button not in ('up','down'): return
                    factor=.86 if event.button=='up' else 1.16
                    for getter,setter in ((ax.get_xlim3d,ax.set_xlim3d),(ax.get_ylim3d,ax.set_ylim3d),(ax.get_zlim3d,ax.set_zlim3d)):
                        lo,hi=getter(); mid=(lo+hi)/2; half=(hi-lo)*factor/2; setter(mid-half,mid+half)
                    canvas.draw_idle()
                canvas.mpl_connect('scroll_event',wheel_zoom)
                redraw_3d(); save3d.setEnabled(True); save3d.clicked.connect(lambda:self.save_3d_figure(fig,rec.molecule_id))
            except Exception as exc:
                loading.setText('3D viewer initialization failed: '+str(exc))
        worker.ready.connect(install_3d); worker.start()
        dlg.exec()
    def save_3d_figure(self, figure, molecule_id):
        safe=''.join(c if c.isalnum() or c in '-_.' else '_' for c in str(molecule_id)) or 'molecule'
        path,_=QFileDialog.getSaveFileName(self,'Save interactive 3D view as PNG',f'{safe}_3D.png','PNG image (*.png)')
        if path:
            if not path.lower().endswith('.png'): path += '.png'
            try: figure.savefig(path,dpi=300,facecolor=figure.get_facecolor(),bbox_inches='tight'); self.statusBar().showMessage(f'3D structure image saved: {path}',6000)
            except Exception as e: QMessageBox.warning(self,'3D PNG export failed',str(e))

    def save_structure_png(self, pixmap, molecule_id):
        safe=''.join(c if c.isalnum() or c in '-_.' else '_' for c in str(molecule_id)) or 'molecule'
        path,_=QFileDialog.getSaveFileName(self,'Save molecular structure as PNG',f'{safe}.png','PNG image (*.png)')
        if path:
            if not path.lower().endswith('.png'): path += '.png'
            if not pixmap.save(path,'PNG'): QMessageBox.warning(self,'PNG export failed','Could not save the molecular structure image.')
            else: self.statusBar().showMessage(f'Structure image saved: {path}',6000)
    def go_engines(self):
        if self.parse_worker and self.parse_worker.isRunning(): QMessageBox.information(self,'Validation in progress','Please wait until molecular validation finishes.'); return
        if not self.records: QMessageBox.warning(self,'No valid molecules','Paste or import at least one valid molecule before continuing.'); return
        self.navigate(1)
    def start_job(self):
        if self.analysis_worker and self.analysis_worker.isRunning():
            QMessageBox.information(self,'Research analysis in progress','Wait for the current research analysis to finish before starting descriptor calculation.'); return
        if self.worker and self.worker.isRunning():
            QMessageBox.information(self,'Calculation in progress','A descriptor calculation is already running.'); return
        engines=[k for k,v in self.engine_boxes.items() if v.isChecked()]
        if not engines: QMessageBox.warning(self,'Select an engine','Choose at least one calculation engine.'); return
        if 'PaDEL-Descriptor' in engines:
            from src.chem_core import find_padel_jar
            if find_padel_jar() is None: QMessageBox.warning(self,'PaDEL engine missing','The PaDEL JAR was not found. Place the complete PaDEL distribution and its licence files in tools\\PaDEL, then restart ChemAnalyzer.'); return
            if java_executable() is None: QMessageBox.warning(self,'Java runtime missing','PaDEL requires Java. Install Java 21 or rebuild the portable folder with the bundled JRE option.'); return
        if 'Mordred' in engines and not self.module_exists('mordred'):
            QMessageBox.warning(self,'Mordred unavailable','Mordred Community is not installed in this environment. Run build_windows.bat to install dependencies.'); return
        rdnames=self.selected_descriptors('RDKit') if 'RDKit' in engines else []
        mdnames=self.selected_descriptors('Mordred') if 'Mordred' in engines else []
        padelnames=self.selected_descriptors('PaDEL-Descriptor') if 'PaDEL-Descriptor' in engines else []
        if 'RDKit' in engines and not rdnames and not self.fp_cb.isChecked(): QMessageBox.warning(self,'No descriptors selected','Select at least one RDKit descriptor or fingerprint.'); return
        if 'PaDEL-Descriptor' in engines and not padelnames: QMessageBox.warning(self,'No PaDEL modules selected','Select at least one PaDEL descriptor or fingerprint module.'); return
        if 'Mordred' in engines and not mdnames: QMessageBox.warning(self,'No descriptors selected','Select at least one Mordred descriptor.'); return
        estimated_columns=len(rdnames)+len(mdnames)
        if 'RDKit' in engines and self.fp_cb.isChecked(): estimated_columns+=2215
        if 'PaDEL-Descriptor' in engines:
            estimated_columns+=sum(1 for x in padelnames if x in {'AcidicGroupCount','ALOGP','APol','AtomCount','Autocorrelation','BCUT','Crippen','Topological','TPSA','Weight'})*5
            if any(x in padelnames for x in ('Autocorrelation3D','CPSA','GravitationalIndex','LengthOverBreadth','MomentOfInertia','PetitjeanShapeIndex','RDF','WHIM')): estimated_columns+=430
            if any(x in padelnames for x in ('Fingerprinter','ExtendedFingerprinter','EStateFingerprinter','GraphOnlyFingerprinter','MACCSFingerprinter','PubchemFingerprinter','SubstructureFingerprinter','SubstructureFingerprintCount','KlekotaRothFingerprinter','KlekotaRothFingerprintCount','AtomPairs2DFingerprinter','AtomPairs2DFingerprintCount')): estimated_columns+=1000
        estimated_cells=len(self.records)*max(1,estimated_columns)
        if estimated_cells>5_000_000:
            approx_gb=estimated_cells*24/(1024**3)
            answer=QMessageBox.question(self,'Large descriptor matrix',f'This job may create approximately {estimated_cells:,} data cells (rough estimate: {approx_gb:.1f} GB before temporary processing overhead). Large jobs may require substantial RAM. Continue?',QMessageBox.Yes|QMessageBox.No,QMessageBox.No)
            if answer!=QMessageBox.Yes:return
        self.auto_next_timer.stop(); self.activity_timer.start(); self._job_message='Preparing job'; self._activity_frame=0; self.next_step_btn.hide(); self.run_btn.setEnabled(False); self.cancel_btn.setEnabled(True); self.progress.show(); self.progress_text.show(); self.cancel_btn.show(); self.progress.setValue(0); self.progress_text.setText('0%'); self.job_label.setText('Preparing job…'); self.status_label.setText('Calculation running')
        self.worker=JobWorker(self.records,engines,rdnames,mdnames,padelnames,self.fp_cb.isChecked(),self.three_cb.isChecked(),self.thread_spin.value(),{'strip_salts':self.strip_salts_cb.isChecked(),'neutralize':self.neutralize_cb.isChecked(),'canonicalize_tautomers':self.tautomer_cb.isChecked()})
        self.results=None; self._results_ui_loaded=False; self._plots_dirty=True; self.result_gallery.clear(); self.result_gallery_shown=0; self.table.setModel(DataFrameModel(pd.DataFrame(),self.table)); self.result_summary.setText('Waiting for the first calculated rows…'); self.navigate(2); self.worker.progress.connect(self.on_progress); self.worker.partial_data.connect(self.on_partial_data); self.worker.finished_data.connect(self.on_finished); self.worker.failed.connect(self.on_failed); self.worker.start()
    def on_partial_data(self,frame):
        self.results=frame.copy(); self._results_ui_loaded=True; self._plots_dirty=True
        self.table.setModel(DataFrameModel(self.results,self.table))
        if self.results.shape[1]>1: self.table.setColumnWidth(1,320)
        self.result_summary.setText(f'{len(self.results):,} molecules currently available · calculation in progress')

    def on_progress(self,pct,msg): self.progress.setValue(pct); self.progress_text.setText(f'{pct}%'); self._job_message=msg; self.job_label.setText(f'{self._activity_frames[self._activity_frame]}  {msg}'); self.status_label.setText('Calculation running')
    def _animate_job_status(self):
        if self.worker and self.worker.isRunning() and self._job_message:
            self._activity_frame=(self._activity_frame+1)%len(self._activity_frames)
            self.job_label.setText(f'{self._activity_frames[self._activity_frame]}  {self._job_message}')
    def cancel_job(self):
        if self.worker and self.worker.isRunning(): self.worker.cancel(); self.cancel_btn.setEnabled(False); self.job_label.setText('Cancellation requested…')
    def on_finished(self,df):
        self.activity_timer.stop()
        self.results=df; self.original_results=df.copy(); self._results_ui_loaded=False; self._plots_dirty=True; self.result_gallery.clear(); self.result_gallery_shown=0; self.run_btn.setEnabled(True); self.cancel_btn.setEnabled(False); self.progress.hide(); self.progress_text.hide(); self.cancel_btn.hide(); self.status_label.setText('Completed'); self.job_label.setText('Calculation completed'); self.progress.setValue(100); self.progress_text.setText('100%'); self.result_summary.setText(f'{len(df):,} molecules · {max(0,len(df.columns)-2):,} descriptor columns')
        self.result_log.setPlainText(f'Application: {APP_NAME} {APP_VERSION}\nTimestamp: {datetime.now().isoformat(timespec="seconds")}\nMolecules: {len(df)}\nColumns: {len(df.columns)}\nEngines: {", ".join(k for k,v in self.engine_boxes.items() if v.isChecked())}\n3D requested: {self.three_cb.isChecked()}\n\nInvalid input rows skipped: {len(self.input_errors)}\n')
        for b in (self.export_csv,self.export_xlsx,self.export_pdf,self.export_html,self.export_sdf): b.setEnabled(True)
        self._results_ui_loaded=False; self._plots_dirty=True
        if hasattr(self,'chem_activity_combo'):
            self.chem_activity_combo.clear()
            for column in self.results.select_dtypes(include='number').columns: self.chem_activity_combo.addItem(str(column))
        self._next_step_seconds=0; self.next_step_btn.hide(); self.job_label.setText('Calculation complete · Results are ready'); self.statusBar().showMessage('Calculation finished. Results are ready in the workspace.',5000); QTimer.singleShot(0,self.populate_results)
    def _advance_countdown(self):
        self._next_step_seconds-=1
        if self._next_step_seconds<=0:
            self.auto_next_timer.stop(); self._open_results_now()
        else:
            self.job_label.setText(f'Calculation complete · Results opening in {self._next_step_seconds} seconds')
    def _open_results_now(self):
        self.activity_timer.stop(); self.auto_next_timer.stop(); self.next_step_btn.hide(); self.navigate(2)
        self.job_label.setText('Results ready'); self.status_label.setText('Completed')
    def on_failed(self,msg):
        self.activity_timer.stop(); self.auto_next_timer.stop(); self.next_step_btn.hide()
        self.run_btn.setEnabled(True); self.cancel_btn.setEnabled(False); self.progress.hide(); self.progress_text.hide(); self.cancel_btn.hide(); self.status_label.setText('Job ended'); self.job_label.setText('Calculation failed / cancelled'); self.result_log.setPlainText(msg); QMessageBox.critical(self,'Calculation did not complete',msg[:3000]);
    def show_column_tooltip(self,section):
        if self.table.model() is None:return
        name=self.table.model().headerData(section,Qt.Horizontal,Qt.ToolTipRole)
        if name: QToolTip.showText(QCursor.pos(),str(name),self.table.horizontalHeader())

    def populate_results(self):
        if self.results is None:return
        self.table.setModel(DataFrameModel(self.results,self.table))
        self.table.setColumnWidth(0,170)
        if self.results.shape[1]>1: self.table.setColumnWidth(1,320)
        self._results_ui_loaded=True
        self._plots_dirty=True
        # Do not construct dozens of molecule cards or render plots during page
        # navigation. Those tabs populate only when the user actually opens them.

    def on_result_tab_changed(self,index):
        if self.results is None:return
        if not self._results_ui_loaded:
            QTimer.singleShot(0,self.populate_results)
        if index==1 and self.result_gallery.count()==0:
            QTimer.singleShot(0,self.load_more_result_gallery)
        elif index==3 and self._plots_dirty:
            self.plot_status.setText('Preparing plots in the background view…')
            QTimer.singleShot(0,self.refresh_plots)
    def load_more_result_gallery(self):
        end=min(len(self.records),self.result_gallery_shown+80)
        for rec in self.records[self.result_gallery_shown:end]:
            item=QListWidgetItem(); item.setSizeHint(QSize(380,112)); self.result_gallery.addItem(item); card=MoleculeCard(rec); card.double_clicked.connect(self.show_record_structure); self.result_gallery.setItemWidget(item,card)
        self.result_gallery_shown=end
    def result_gallery_scroll(self,value):
        bar=self.result_gallery.verticalScrollBar()
        if value>=bar.maximum()-180 and self.result_gallery_shown<len(self.records): self.load_more_result_gallery()
    def copy_table_cells(self,pos):
        menu=QMenu(self); action=menu.addAction('Copy selected cells (tab-delimited)'); chosen=menu.exec(self.table.viewport().mapToGlobal(pos))
        if chosen:
            indexes=self.table.selectionModel().selectedIndexes()
            if not indexes: return
            rows=sorted(set(i.row() for i in indexes)); cols=sorted(set(i.column() for i in indexes)); lines=[]
            for r in rows:
                vals=[]
                for c in cols:
                    ix=self.table.model().index(r,c); vals.append(str(self.table.model().data(ix,Qt.DisplayRole) or ''))
                lines.append('\t'.join(vals))
            QApplication.clipboard().setText('\n'.join(lines))
    def export_result(self,kind):
        if self.results is None:return
        ext={'csv':'csv','xlsx':'xlsx','pdf':'pdf','html':'html','sdf':'sdf'}[kind]; path,_=QFileDialog.getSaveFileName(self,'Export results',f'ChemAnalyzer_results.{ext}',f'{ext.upper()} (*.{ext})')
        if not path:return
        try:
            if kind=='csv': self.results.to_csv(path,index=False)
            elif kind=='xlsx': self.results.to_excel(path,index=False,engine='openpyxl')
            elif kind=='html': self.results.to_html(path,index=False,border=0)
            elif kind=='sdf':
                writer=Chem.SDWriter(path)
                try:
                    for i,rec in enumerate(self.records):
                        row=self.results.iloc[i] if i < len(self.results) else None
                        row_smiles=str(row['SMILES']) if row is not None and 'SMILES' in row else rec.smiles
                        mol=Chem.MolFromSmiles(row_smiles) or Chem.Mol(rec.mol); mol.SetProp('_Name',rec.molecule_id); mol.SetProp('SMILES',row_smiles)
                        if row is not None:
                            for col,val in row.items():
                                if col not in ('Molecule ID','SMILES') and pd.notna(val): mol.SetProp(str(col),str(val))
                        writer.write(mol)
                finally: writer.close()
            elif kind=='pdf':
                from reportlab.lib import colors
                from reportlab.lib.pagesizes import landscape, A4
                from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle
                from reportlab.lib.styles import getSampleStyleSheet
                doc=SimpleDocTemplate(path,pagesize=landscape(A4),rightMargin=24,leftMargin=24,topMargin=24,bottomMargin=24); styles=getSampleStyleSheet(); story=[Paragraph('InSilicoPulse ChemAnalyzer — Descriptor Report',styles['Title']),Paragraph(f'{len(self.results)} molecules · {len(self.results.columns)-2} descriptor columns · {datetime.now():%Y-%m-%d %H:%M}',styles['Normal']),Spacer(1,12)]
                cols=list(self.results.columns); maxcols=9; use=cols[:maxcols]
                data=[[str(x)[:24] for x in use]]
                for _,row in self.results.iterrows(): data.append([str(row[x])[:28] for x in use])
                t=Table(data,repeatRows=1); t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#17304b')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('GRID',(0,0),(-1,-1),.25,colors.HexColor('#AAB7C4')),('FONTSIZE',(0,0),(-1,-1),6),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#F1F5F9')]),('VALIGN',(0,0),(-1,-1),'MIDDLE')]))
                story.append(Paragraph(f'Preview of first {len(use)} columns. Full descriptor matrix is available in CSV/Excel export.',styles['Italic'])); story.append(t); doc.build(story)
            QMessageBox.information(self,'Export complete',f'Saved: {path}')
        except Exception as e: QMessageBox.critical(self,'Export failed',str(e))

    def closeEvent(self,event):
        self._write_recovery_snapshot()
        active=[]
        if self.worker and self.worker.isRunning(): self.worker.cancel(); active.append(self.worker)
        if self.catalog_worker and self.catalog_worker.isRunning(): active.append(self.catalog_worker)
        if self.parse_worker and self.parse_worker.isRunning(): active.append(self.parse_worker)
        if active:
            for thread in active: thread.wait(2500)
            if any(t.isRunning() for t in active):
                QMessageBox.warning(self,'Background task still running','A background task is still finishing. Please wait a moment and close the application again.')
                event.ignore(); return
        event.accept()

def main():
    def _log_uncaught(exc_type, exc_value, exc_tb):
        try:
            log=Path.home()/'Documents'/'InSilicoPulse ChemAnalyzer'/'Recovery'/'crash.log'; log.parent.mkdir(parents=True,exist_ok=True)
            with log.open('a',encoding='utf-8') as f: f.write('\n\n'+datetime.now().isoformat()+'\n'+''.join(traceback.format_exception(exc_type,exc_value,exc_tb)))
        except Exception: pass
        sys.__excepthook__(exc_type,exc_value,exc_tb)
    sys.excepthook=_log_uncaught
    app=QApplication(sys.argv); app.setApplicationName(APP_NAME); app.setStyle('Fusion'); app.setStyleSheet(STYLE)
    w=MainWindow(); w.show(); sys.exit(app.exec())
if __name__=='__main__': main()
