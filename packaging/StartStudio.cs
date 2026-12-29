using System;
using System.IO;
using System.IO.Compression;
using System.Reflection;
using System.Windows.Forms;
using System.Diagnostics;
using System.Globalization;
using System.Drawing;

[assembly: AssemblyVersion("1.0.9.0")]
[assembly: AssemblyProduct("OmniSyn Studio")]
class StartStudio {
    const string version = "1.0.9";
    static bool zh = CultureInfo.CurrentUICulture.TwoLetterISOLanguageName=="zh";
    static string T(string en,string cn){return zh ? cn : en;}
    [STAThread]
    static int Main(string[] args) {
        Application.EnableVisualStyles();
        bool test=args.Length==1 && args[0]=="--test-example";
        try {
            string root=Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),"OmniSyn","Apps");
            if(test) root=Path.Combine(Path.GetTempPath(),"OmniSynVerify-"+Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(root);
            string dest=Path.Combine(root,version);
            string exe=Path.Combine(dest,"OmniSyn_Studio.exe");
            bool first=!File.Exists(exe);
            if(first) {
                if(Directory.Exists(dest)) throw new IOException(T("Incomplete installation. Rename this folder and try again: ","安装目录不完整，请先重命名后重试：")+dest);
                string temp=Path.Combine(root,"tmp-"+Guid.NewGuid().ToString("N").Substring(0,12));
                Directory.CreateDirectory(temp);
                using(Form window=new Form())
                using(Stream input=Assembly.GetExecutingAssembly().GetManifestResourceStream("payload.zip"))
                using(ZipArchive zip=new ZipArchive(input,ZipArchiveMode.Read)) {
                    window.Text="OmniSyn Studio "+version;
                    window.ClientSize=new Size(460,118);
                    window.StartPosition=FormStartPosition.CenterScreen;
                    window.FormBorderStyle=FormBorderStyle.FixedDialog;
                    window.ControlBox=false;
                    var title=new Label{Left=20,Top=18,Width=420,Height=24,Text=T("Preparing OmniSyn for this user…","正在为当前用户准备 OmniSyn…")};
                    var bar=new ProgressBar{Left=20,Top=47,Width=420,Height=17,Maximum=zip.Entries.Count};
                    var location=new Label{Left=20,Top=77,Width=420,Height=30,AutoEllipsis=true,Text=dest};
                    window.Controls.AddRange(new Control[]{title,bar,location});
                    if(!test) window.Show();
                    const string prefix="OmniSyn_Studio/";
                    foreach(ZipArchiveEntry item in zip.Entries) {
                        if(!item.FullName.StartsWith(prefix,StringComparison.Ordinal)) throw new InvalidDataException();
                        string file=Path.GetFullPath(Path.Combine(temp,item.FullName.Substring(prefix.Length)));
                        if(!file.StartsWith(temp+Path.DirectorySeparatorChar,StringComparison.OrdinalIgnoreCase)) throw new InvalidDataException();
                        Directory.CreateDirectory(Path.GetDirectoryName(file));
                        using(var src=item.Open())
                        using(var dst=new FileStream(file,FileMode.CreateNew,FileAccess.Write,FileShare.None)){
                            src.CopyTo(dst);
                            if(dst.Length!=item.Length)throw new InvalidDataException();
                        }
                        if(!test) {bar.Value++;Application.DoEvents();}
                    }
                    if(!File.Exists(Path.Combine(temp,"OmniSyn_Studio.exe")))throw new InvalidDataException();
                    Directory.Move(temp,dest);
                }
                if(!test && MessageBox.Show(T("Ready. Create a desktop shortcut?","准备完成。是否创建桌面快捷方式？")+"\n"+dest,"OmniSyn Studio",MessageBoxButtons.YesNo)==DialogResult.Yes){
                    try{
                        string link=Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.DesktopDirectory),"OmniSyn Studio "+version+".lnk");
                        if(!File.Exists(link)){
                            dynamic shell=Activator.CreateInstance(Type.GetTypeFromProgID("WScript.Shell"));
                            dynamic shortcut=shell.CreateShortcut(link);
                            shortcut.TargetPath=exe;
                            shortcut.WorkingDirectory=dest;
                            shortcut.Save();
                        }
                    }catch(Exception){MessageBox.Show(T("Shortcut unavailable. Launch directly from: ","无法创建快捷方式，可在此目录直接打开：")+dest);}
                }
            }
            var info=new ProcessStartInfo(exe,test?"--test-example":""){UseShellExecute=false,WorkingDirectory=dest};
            if(test){
                info.RedirectStandardError=true;
                info.RedirectStandardOutput=true;
                info.EnvironmentVariables["LOCALAPPDATA"]=root;
            }
            using(var proc=Process.Start(info)){
                if(!test)return 0;
                proc.BeginOutputReadLine();
                string msg=proc.StandardError.ReadToEnd();
                proc.WaitForExit();
                File.WriteAllText(Path.Combine(root,"test.log"),msg);
                return proc.ExitCode;
            }
        } catch(Exception e){
            if(!test) MessageBox.Show(T("Cannot start. Check free disk space and write permissions.","启动失败，请检查剩余磁盘空间和写入权限。")+"\n"+e.Message,"OmniSyn Studio",MessageBoxButtons.OK,MessageBoxIcon.Error);
            return 10;
        }
    }
}
