import json, os, sys, subprocess, time, zipfile, shlex, codecs
from datetime import datetime
from pathlib import Path
import pandas as pd
from PySide6.QtCore import QProcess, QProcessEnvironment, QTimer, Qt, QSignalBlocker
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QPushButton,QLineEdit,
    QCheckBox,QComboBox,QPlainTextEdit,QFileDialog,QMessageBox,QLabel,QProgressBar,QSpinBox,QDoubleSpinBox)
from .projects import read_project,available
from omnisyn.project import record,digest


class Projects:
    def open_results(self):
        from PySide6.QtGui import QDesktopServices
        from PySide6.QtCore import QUrl
        if self._root and self._root.is_dir():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(self._root)))
        else:
            self.message('No results yet / 请先运行分析')

    def run_example(self):
        import tempfile, random
        from PySide6.QtCore import QStandardPaths
        if self._worker is not None:
            return
        try:
            docs=QStandardPaths.writableLocation(QStandardPaths.DocumentsLocation) or Path.home()
            base=Path(getattr(self,'_test_docs',docs))/'OmniSyn'/'Examples'
            base.mkdir(parents=True,exist_ok=True)
            directory=Path(tempfile.mkdtemp(prefix='Synthetic_',dir=base))
            rng=random.Random(42)
            proteins=['M'+''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY',k=125)) for _ in range(40)]
            argv=['run','--mode','seq','--outdir',str(directory)]
            for side in 'ab':
                gff=directory/(side+'.gff3')
                fa=directory/(side+'.fa')
                argv.extend(['--gff-'+side,str(gff),'--pep-'+side,str(fa)])
                with gff.open('w',encoding='ascii') as g, fa.open('w',encoding='ascii') as f:
                    print('##gff-version 3',file=g)
                    for i,seq in enumerate(proteins):
                        gene=side+str(i)
                        print('>'+gene+'.1',seq,sep='\n',file=f)
                        for kind,attr in [('gene','ID='+gene),('mRNA',f'ID={gene}.1;Parent={gene}')]:
                            print(side+'_chr1','synthetic',kind,i*1000+1,i*1000+378,'.','+','.',attr,sep='\t',file=g)

            self.start_process(argv,directory,False,example=True)
            self.message(self.local('Running synthetic example…'))
        except Exception as exc:
            QMessageBox.warning(self,self.local('Pipeline Error'),str(exc))

    def restore_tools(self):
        for field,key in [(self.foldseek_path,'foldseek'),(self.model_dir,'prostt5')]:
            field.setText(self._prefs.value('tools/'+key,''))
            field.textChanged.connect(self.refresh_tools)
        self.refresh_tools()

    def check_structure(self,exe,model,structures=False):
        from omnisyn.utils.runner import find_executable
        if exe:
            path=Path(exe)
            if not (path.is_absolute() and path.is_file() and path.name.lower() in ('foldseek.exe','foldseek')):
                raise ValueError('Select foldseek.exe / 请选择本机可信的 foldseek.exe')
        elif not find_executable(['foldseek']):
            raise ValueError('Select Foldseek or import 3Di .m8 / 请选择 Foldseek 或导入预计算 3Di .m8')
        if not structures:
            path=Path(model or '')
            weights=path/'prostt5-f16.gguf' if path.is_dir() else path
            if not model or not weights.is_file():
                raise ValueError('Select the folder containing prostt5-f16.gguf / 请选择含 prostt5-f16.gguf 的模型目录')
            with weights.open('rb') as f:
                if f.read(4)!=b'GGUF':
                    raise ValueError('Invalid GGUF header / 模型文件头无效')

    def refresh_tools(self,*_):
        from omnisyn.utils.runner import find_executable
        aligner=find_executable(['diamond','mmseqs','blastp'])
        label=Path(aligner).name if aligner else ('未找到' if self.zh else 'missing')
        try:
            self.check_structure(self.foldseek_path.text().strip(),self.model_dir.text().strip() or os.getenv('OMNISYN_PROSTT5_DIR'))
            tip='已找到程序和模型' if self.zh else 'tool and model found'
        except (ValueError,OSError):
            tip='可选：选择程序和模型，或导入 .m8' if self.zh else 'optional: select tool and model or import .m8'
        self.tool_status.setText(('序列比对：' if self.zh else 'Sequence: ')+label+'  |  3Di: '+tip)

    def save_tools(self):
        exe=self.foldseek_path.text().strip()
        model=self.model_dir.text().strip()
        try:
            if exe or model:
                self.check_structure(exe,model,structures=not model)
        except (ValueError,OSError) as exc:
            QMessageBox.warning(self,'3Di',str(exc))
            return
        self._prefs.setValue('tools/foldseek',exe)
        self._prefs.setValue('tools/prostt5',model)
        self._prefs.sync()
        self.message('已保存本机 3Di 设置' if self.zh else 'Local 3Di settings saved')

    def project_tab(self):
        tab=QWidget()
        box=QVBoxLayout(tab)
        self.history=QComboBox()
        box.addWidget(self.history)
        open_files=QPushButton("Open result folder")
        open_files.clicked.connect(self.open_results)
        box.addWidget(open_files)
        def button(name,slot,layout=box):
            btn=QPushButton(name)
            btn.clicked.connect(slot)
            layout.addWidget(btn)
            return btn
        button('Reopen recent project',lambda:self._load_run_dir(Path(self.history.currentText())) if self.history.currentText() else None)
        self.project_note=QPlainTextEdit()
        self.project_note.setReadOnly(True)
        self.project_note.setMaximumHeight(110)
        box.addWidget(self.project_note)
        self.tables=QComboBox()
        box.addWidget(self.tables)
        self.grade_box=QComboBox()
        for value,label in [('', 'All / 全部证据'),('High','High / 高支持'),('Supported','Supported / 有支持'),
                            ('Candidate','Candidate / 待验证'),('Conflicting','Conflicting / 有冲突')]:
            self.grade_box.addItem(label,value)
        self.grade_box.setVisible(False)
        self.grade_box.currentIndexChanged.connect(lambda:self.browse())
        box.addWidget(self.grade_box)
        self.gene=QLineEdit()
        self.gene.setPlaceholderText('Filter rows by gene ID or text')
        box.addWidget(self.gene)
        self.rows=QPlainTextEdit()
        self.rows.setReadOnly(True)
        self.rows.setLineWrapMode(QPlainTextEdit.NoWrap)
        box.addWidget(self.rows)
        self.offset=0
        nav=QHBoxLayout()
        box.addLayout(nav)
        button('Previous',lambda:self.browse(-1),nav)
        button('Next',lambda:self.browse(1),nav)
        button('Locate anchor',self.locate,nav)
        button('Export verified results ZIP',self.archive)
        self.tables.currentIndexChanged.connect(lambda:self.browse())
        self.gene.returnPressed.connect(lambda:self.browse())
        self._root=None
        self._meta={}
        return tab

    def browse(self,step=0):
        if self.tables.currentIndex()<0:
            self.rows.clear()
            return
        df=self._frames[self.tables.currentIndex()]
        has_grades='evidence_grade' in df.columns
        self.grade_box.setVisible(has_grades)
        if has_grades and self.grade_box.currentData():
            df=df[df.evidence_grade==self.grade_box.currentData()]
        q=self.gene.text().strip()
        if q:
            df=df[df.astype(str).apply(lambda col:col.str.contains(q,case=False,regex=False)).any(axis=1)]
        self.offset=max(0,min(self.offset+step*100,max(0,(len(df)-1)//100*100))) if step else 0
        self.rows.setPlainText(f'{self.offset+1 if len(df) else 0}–{min(self.offset+100,len(df))} / {len(df)}\n'+
                               df.iloc[self.offset:self.offset+100].to_csv(index=False,sep='\t'))

    def locate(self):
        gene=self.gene.text().strip()
        a=self._dataset.anchors
        if not gene or a is None or 'micro' not in available(self._dataset) or gene not in set(a.gene_a.astype(str))|set(a.gene_b.astype(str)):
            self.message(self.local('Enter an exact anchor gene in a pair or self project'))
            return
        if gene not in set(a.gene_a.astype(str)):
            gene=str(a.loc[a.gene_b.astype(str)==gene,"gene_a"].iloc[0])
        self.edit_around_gene.setText(gene)
        self.edit_region.clear()
        self.tabs.setCurrentIndex(0)
        with QSignalBlocker(self.combo_chart):
            self.combo_chart.setCurrentIndex(self.combo_chart.findData('micro'))
        self.render_current_figure()

    def archive(self):
        if not self._root or not self._meta:
            self.message(self.local('Only verified projects can be exported'))
            return
        dest,_=QFileDialog.getSaveFileName(self,self.local('Export verified results ZIP'),filter='ZIP (*.zip)')
        if not dest:
            return
        try:
            members=[]
            if Path(dest).resolve().is_relative_to(self._root):
                raise ValueError("Save outside project / 请保存到项目目录以外")
            for rel,h in self._meta['files'].items():
                p=(self._root/rel).resolve()
                if not p.is_relative_to(self._root) or digest(p)!=h:
                    raise ValueError('Changed / 已变更: '+rel)
                members.append((p,p.relative_to(self._root)))
            with zipfile.ZipFile(dest,'x',8) as z:
                for p,name in members:
                    z.write(p,name)
                z.writestr('project.json',json.dumps(self._meta,indent=2,ensure_ascii=False))
            self.message('Exported '+dest)
        except Exception as exc:
            QMessageBox.warning(self,'ZIP',str(exc))

    def refresh_tables(self):
        ds=self._dataset
        fields=[('Anchors / 锚点',ds.anchors),('Blocks / 区块',ds.blocks),('Dup / 复制',ds.dup_genes),
                ('WGD',ds.wgd_peaks),('Genes A',ds.bed_a),('Genes B',ds.bed_b)]
        for i,ev in enumerate(getattr(ds,'evidence',[])):
            tag=' → '.join(ds.pair_labels(i)) if ds.multi_species else ''
            fields.append(('Evidence / 同源证据 '+tag,ev))
        if ds.multi_blocks:
            for i,(anchors,blocks) in enumerate(zip(ds.multi_micro_anchors,ds.multi_blocks)):
                tag=' → '.join(ds.pair_labels(i))
                fields.extend([(tag+' anchors',anchors),(tag+' blocks',blocks)])
        with QSignalBlocker(self.tables):
            self.tables.clear()
            self._frames=[]
            for name,df in fields:
                if df is not None:
                    self.tables.addItem(f'{name} ({len(df)})')
                    self._frames.append(df)
        self.grade_box.setCurrentIndex(0)
        self.gene.clear()
        self.browse()
        keys=available(ds)
        with QSignalBlocker(self.combo_chart):
            for i in range(self.combo_chart.count()):
                self.combo_chart.model().item(i).setEnabled(self.combo_chart.itemData(i) in keys)
            if self.combo_chart.currentData() not in keys:
                self.combo_chart.setCurrentIndex(next((i for i in range(self.combo_chart.count()) if self.combo_chart.itemData(i) in keys),-1))
        self.project_note.setPlainText(str(self._root or 'DEMO')+'\n'+
            (json.dumps(self._meta.get('parameters'),ensure_ascii=False) if self._meta else
             ('Legacy: unchecked; optional files ignored / 旧版，未核实附加结果' if self._root else 'Example data only / 仅示例')))

    def reset_view(self):
        self._last_prefix=None
        self._sequence_map=None
        if hasattr(self,"map_button"):
            self.map_button.setEnabled(False)
        self.canvas._pixmap_item=None
        self.canvas._scene.clear()
        for btn in self.export_buttons:
            btn.setEnabled(False)

    def _load_run_dir(self,run_dir):
        try:
            root=Path(run_dir).resolve()
            ds,meta=read_project(root)
        except Exception as exc:
            QMessageBox.warning(self,self.local('Cannot open project'),str(exc))
            return False
        self._root,self._meta=root,meta
        self._multi_project=ds if ds.multi_blocks else None
        self._view_states.clear()
        self._choices.clear()
        self._thumbs.clear()
        self._scope=0
        self.activate_dataset(ds)
        self.badge('Dataset: '+root.name+('' if meta else ' [legacy / 旧版]'))
        old=[self.history.itemText(i) for i in range(self.history.count())]
        self.history.clear()
        self.history.addItems(([str(root)]+[x for x in old if x!=str(root)])[:15])
        self._prefs.setValue('projects',[self.history.itemText(i) for i in range(self.history.count())])
        self.result_btn.setEnabled(True)
        self.refresh_guide()
        self.pages.setCurrentWidget(self.gallery)
        self.gallery.verticalScrollBar().setValue(0)
        self.message(self.local('Project loaded; select a chart to preview'))
        return True

    def activate_dataset(self,ds):
        self.reset_view()
        self._chart_titles={}
        self._current_key=None
        self.edit_hl_chrom.clear()
        self.combo_color_by.setCurrentIndex(0)
        self._dataset=ds
        self.edit_sp_a.setText(ds.species_a)
        self.edit_sp_b.setText(ds.species_b)
        for edit in [self.edit_genome_fa,self.edit_repeat_track,self.edit_region,self.edit_hl_groups,
                     self.edit_around_gene,self.edit_chroms_a,self.edit_title]:
            edit.clear()
        self.combo_quota.setCurrentIndex(0)
        self.spin_min_anc.setValue(1)
        if ds.anchors is not None and len(ds.anchors):
            largest=ds.blocks.loc[ds.blocks.n_anchors.idxmax(),"block_id"]
            region=ds.anchors[ds.anchors.block_id==largest]
            if len(region):
                self.edit_around_gene.setText(str(region.iloc[len(region)//2].gene_a))
        self.refresh_tables()

    def _on_open_multi_dir(self):
        self._on_open_run_dir()

    def advanced(self,form,picker):
        self.foldseek_path,row=picker('Select foldseek.exe (optional)')
        form.addRow('Foldseek:',row)
        self.model_dir,row=picker('ProstT5 model folder',is_dir=True)
        form.addRow('ProstT5:',row)
        save=QPushButton('Check and save 3Di settings')
        save.clicked.connect(self.save_tools)
        form.addRow(save)
        self.params={}
        for name,lo,hi,value in [('permutations',0,1000000,200),('threads',0,256,0),
                                 ('seed',0,2147483647,42),('fdr',0.,1.,0.01),
                                 ('cscore',0.,1.,0.7),('cscore-3di',0.,1.,0.5),
                                 ('top-k',1,10000,5),('max-gap',1,10000,25),('min-anchors',2,10000,5),
                                 ('min-score',0,1000000,200),('min-pep-len',1,10000,20)]:
            widget=QDoubleSpinBox() if isinstance(value,float) else QSpinBox()
            if isinstance(value,float):
                widget.setDecimals(5)
            widget.setRange(lo,hi)
            widget.setValue(value)
            self.params[name]=widget
            form.addRow(name,widget)
        self.adapt=QCheckBox('Adaptive tandem (paired) / 自适应串联折叠（跨物种）')
        self.auto_perm=QCheckBox('Auto permutations / 自动置换（建议上限 10000）')
        self.compete=QCheckBox('Local competition / 双侧局部竞争（含自适应）')
        form.addRow(self.adapt)
        self.tandem_profile,row=picker('Tandem JSON / 串联参数')
        form.addRow('Tandem JSON',row)
        form.addRow(self.compete)
        form.addRow(self.auto_perm)
        self.aligner=QComboBox()
        self.aligner.addItems(['auto','diamond','blastp','mmseqs'])
        form.addRow('Aligner',self.aligner)
        self.policy=QComboBox()
        self.policy.addItems(['complement','union'])
        form.addRow('Hybrid policy',self.policy)

    def complete_pairs(self):
        """Launch a new sibling project with the original multi settings, never replay raw argv."""
        ds=self._multi_project
        if ds is None or not self._meta or self._worker is not None:
            return
        n=len(ds.multi_species)
        missing=n*(n-1)//2-len(ds.multi_blocks)
        if missing<=0:
            return
        params=self._meta["parameters"]
        if params.get("hits_list") or params.get("hits_3di_list"):
            QMessageBox.warning(self,"OmniSyn","Supply the complete ordered hits list using the CLI. / 原项目使用预计算命中，请通过命令行提供全部物种对命中表。")
            return
        manifest=Path(self._meta["cwd"])/params["manifest"]
        if not manifest.is_file():
            QMessageBox.warning(self,"OmniSyn","Missing manifest; select it in Import data. / 找不到原始清单，请从导入数据页选择清单及复用目录。")
            return
        dest=QFileDialog.getExistingDirectory(self,"New output parent / 选择新结果的保存位置",str(self._root.parent))
        if not dest:
            return
        if Path(dest).resolve().is_relative_to(self._root):
            QMessageBox.warning(self,"OmniSyn","Choose a folder outside the source project / 请保存到原项目目录外")
            return
        question=(f"将核对并复用 {len(ds.multi_blocks)} 对，补算 {missing} 对。沿用原参数，新建结果目录。"
                  if self.zh else f"Verify and reuse {len(ds.multi_blocks)} pairs and compute {missing} with the original settings in a new folder.")
        if QMessageBox.question(self,"OmniSyn",question+"\n"+str(manifest)+"\n→ "+dest)!=QMessageBox.Yes:
            return
        argv=["multi","--manifest",str(manifest),"--comparison","all","--reuse-from",str(self._root),"--outdir",dest,"--plot"]
        for key in ("mode","aligner","hybrid_policy","prostt5_dir","min_pep_len","evalue","cscore",
                    "evalue_3di","cscore_3di","top_k","max_gap","min_anchors","min_score","tandem_max_gap",
                    "permutations","fdr","seed","threads","tandem_overlap","tandem_peak","competition_ratio"):
            if params.get(key) is not None:
                argv.extend(["--"+key.replace("_","-"),str(params[key])])
        for key in ("cpu","skip_ks","no_collapse_tandem","adaptive_tandem","auto_permutations","tandem_competition"):
            if params.get(key) is True:
                argv.append("--"+key.replace("_","-"))
        self._launch_worker(argv,dest,True,inherit=True)

    def _launch_worker(self,argv,outdir,is_multi,inherit=False):
        try:
            self.start_process(argv,outdir,is_multi,inherit=inherit)
        except Exception as exc:
            QMessageBox.warning(self,self.local('Pipeline Error'),str(exc))

    def start_process(self,argv,outdir,is_multi,example=False,inherit=False):
        if self._worker is not None:
            raise ValueError(self.local('Task running; cancel before closing'))
        from omnisyn.cli import build_parser
        from omnisyn.project import validate
        from omnisyn.utils.runner import find_executable
        root=Path(outdir).resolve()/datetime.now().strftime('OmniSyn_%Y%m%d_%H%M%S_%f')
        argv[argv.index('--outdir')+1]=str(root)
        if example:
            argv.extend(['--aligner','diamond','--threads','2','--permutations','200','--plot'])
        elif not inherit:
            self.append_settings(argv)
            if self.plots.isChecked():
                argv.append('--plot')
        try:
            args=build_parser().parse_args(argv)
        except SystemExit as exc:
            raise ValueError("Invalid parameters / 无效的分析参数") from exc
        validate(args)
        exe=self.foldseek_path.text().strip() if args.mode!='seq' and '--hits-3di' not in argv else ''
        if args.mode!='3di' and ('--hits' not in argv or getattr(args,'verify_reverse',False)):
            tools=['diamond','mmseqs','blastp'] if args.aligner=='auto' else [args.aligner]
            if not find_executable(tools):
                raise ValueError('Missing / 未找到: '+', '.join(tools))
        if args.mode!='seq' and '--hits-3di' not in argv:
            self.check_structure(exe, args.prostt5_dir, '--struct-a' in argv and ('--self' in argv or '--struct-b' in argv))
        self.example_running=example
        self.spawn_analysis(argv,root,args,exe)

    def append_settings(self,argv):
        for key,widget in self.params.items():
            argv.extend(['--'+key,str(widget.value())])
        if self.compete.isChecked():
            argv.append('--tandem-competition')
        profile=self.tandem_profile.text().strip()
        if profile:
            from omnisyn.analysis.learn_tandem import read_profile
            argv.extend(read_profile(profile))
        if profile or self.adapt.isChecked() or self.compete.isChecked():
            argv.append('--adaptive-tandem')
        if self.auto_perm.isChecked():
            argv.append('--auto-permutations')
        argv.extend(['--aligner',self.aligner.currentText(),'--hybrid-policy',self.policy.currentText()])
        model=self.model_dir.text().strip() or os.environ.get('OMNISYN_PROSTT5_DIR','')
        if model and argv[argv.index('--mode')+1]!='seq' and '--hits-3di' not in argv:
            argv.extend(['--prostt5-dir',model])

    def spawn_analysis(self,argv,root,args,exe):
        self.estimate_duration(args)
        self.current_root=root
        self.cancelled=False
        self.started=time.monotonic()
        self.decoder=codecs.getincrementaldecoder('utf8')('replace')
        self.log_box.setPlainText(subprocess.list2cmdline(['omnisyn']+argv))
        p=QProcess(self)
        self._worker=p
        env=QProcessEnvironment.systemEnvironment()
        if exe:
            env.insert('OMNISYN_FOLDSEEK_EXE',exe)
        for k,v in [('PYTHONUTF8','1'),('PYTHONUNBUFFERED','1'),('OMP_NUM_THREADS','1')]:
            env.insert(k,v)
        p.setProcessEnvironment(env)
        p.setProcessChannelMode(QProcess.MergedChannels)
        p.readyReadStandardOutput.connect(self.read_process)
        p.finished.connect(self.finish_process)
        p.errorOccurred.connect(lambda e:self.finish_process(1) if e==QProcess.FailedToStart else None)
        self.btn_run_pipe.setEnabled(False)
        self.example_btn.setEnabled(False)
        self.btn_run_multi.setEnabled(False)
        self.cancel_btn.setEnabled(True)
        self.elapsed.setText("0 s")
        self.progress.setRange(0,0)
        self.clock.start(1000)
        self.cancel_btn.ensurePolished()
        self.task_btn.show()
        self.pages.setCurrentWidget(self.progress_page)
        self.run_label.setText(str(root))
        self.nav.setEnabled(False)
        p.start(sys.executable,(['--pipeline'] if getattr(sys,'frozen',False) else ['-m','omnisyn.cli'])+argv)

    def update_clock(self):
        elapsed=int(time.monotonic()-self.started)
        eta=''
        if self.estimate and self.estimate>elapsed:
            eta=f' · ETA ~{round(self.estimate-elapsed)} s'
        self.elapsed.setText(f'{elapsed} s'+eta)

    def estimate_duration(self,args):
        # Only reuse local timing when the parameters and direct file signatures match.
        import hashlib,statistics
        params={k:v for k,v in vars(args).items() if k not in ('func','outdir')}
        files=[]
        for k,v in params.items():
            if isinstance(v,str) and k.startswith(('gff','pep','cds','genome','hits','diagnostics','manifest','prostt5','struct')):
                p=Path(v)
                if p.exists():
                    stat=p.stat()
                    files.append([str(p.resolve()),stat.st_size,stat.st_mtime_ns])
        self.timing_key='timing/'+hashlib.sha256(json.dumps([params,files],sort_keys=True).encode()).hexdigest()
        try:
            values=json.loads(self._prefs.value(self.timing_key,'[]'))
            self.timings=[v for v in values if type(v) in (int,float) and v>0]
        except (ValueError,TypeError):
            self.timings=[]
        self.estimate=statistics.median(self.timings) if self.timings else None

    def read_process(self):
        if self._worker is not None:
            msg=self.decoder.decode(bytes(self._worker.readAllStandardOutput()))
            if msg.strip():
                self.log_box.appendPlainText(msg.rstrip())

    def stop_process(self):
        p=self._worker
        if p is None or p.state()!=QProcess.Running:
            return
        self.cancelled=True
        if sys.platform=='win32' and p.processId()>0:
            subprocess.run(['taskkill.exe','/PID',str(p.processId()),'/T','/F'],
                           capture_output=True,creationflags=subprocess.CREATE_NO_WINDOW)
        if p.state()!=QProcess.NotRunning:
            p.kill()

    def finish_process(self,rc,*unused):
        p=self._worker
        if p is None:
            return
        self.read_process()
        self.clock.stop()
        self.progress.setRange(0,1)
        self.progress.setValue(int(not rc and not self.cancelled))
        self.nav.setEnabled(True)
        self.btn_run_pipe.setEnabled(True)
        self.example_btn.setEnabled(True)
        self.btn_run_multi.setEnabled(True)
        self.cancel_btn.setEnabled(False)
        self._worker=None
        p.deleteLater()
        if self.cancelled:
            self.log_box.appendPlainText(self.local('Cancelled'))
            f=self.current_root/'project.json'
            if f.exists():
                try:
                    info=json.loads(f.read_text(encoding='utf8'))
                    if info.get('status')=='running':
                        record(f.parent,dict(info,status='cancelled'))
                except (ValueError,OSError) as exc:
                    self.log_box.appendPlainText(str(exc))
        elif rc:
            detail=self.log_box.toPlainText()[-1100:]
            if self.zh:
                hint='请检查输入、依赖环境与磁盘权限。'
                for key,reason in [('CUDA','检查显卡驱动、显存和 Foldseek GPU 版本，或改用 CPU。'),('ProstT5','检查离线模型路径和权重文件。'),('Permission','请检查文件读写权限。'),('diamond','请检查 DIAMOND 及蛋白序列格式。'),('Foldseek','请检查结构数据库、模型与 Foldseek 安装。'),('ID','核对注释和比对表的基因 ID。')]:
                    if key.lower() in detail.lower():
                        hint=reason
                        break
                detail=hint+'\n原始日志：\n'+detail
            QMessageBox.warning(self,self.local('Pipeline Error'),detail)
        else:
            if self._load_run_dir(self.current_root):
                self.timings.append(round(time.monotonic()-self.started,2))
                self._prefs.setValue(self.timing_key,json.dumps(self.timings[-5:]))
                if self.example_running:
                    self.edit_title.setText("Synthetic example")
                    self.combo_chart.setCurrentIndex(self.combo_chart.findData('macro'))
                    self.render_current_figure()
                    self.message(self.local("Synthetic example complete • Open Project for files"))
