// Release acceptance aid; not part of the analysis program.
using System;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Security.Cryptography;
using System.Text;
using System.Windows.Forms;
using System.Globalization;
class Verify {
    [STAThread]
    static int Main(string[] args) {
        bool quiet=args.Length==1 && args[0]=="--quiet";
        bool zh=CultureInfo.CurrentUICulture.TwoLetterISOLanguageName=="zh";
        string folder=AppDomain.CurrentDomain.BaseDirectory;
        string name="OmniSyn-Studio-1.0.9.exe";
        string exe=Path.Combine(folder,name);
        string note=Path.Combine(Path.GetTempPath(),"OmniSyn-acceptance-"+Guid.NewGuid().ToString("N")+".txt");
        int code=1;
        string status;
        try {
            string digest;
            using(SHA256 hash=SHA256.Create())
            using(FileStream f=File.OpenRead(exe))
                digest=BitConverter.ToString(hash.ComputeHash(f)).Replace("-","").ToLowerInvariant();
            if(!File.ReadAllLines(Path.Combine(folder,"SHA256SUMS.txt")).Contains(digest+"  "+name))
                throw new InvalidDataException("SHA256 mismatch / 校验失败");
            if(!quiet && MessageBox.Show(zh?"将临时解包并运行模拟示例，可能需要几分钟。是否继续？":"Extract a temporary copy and run the synthetic example? This may take a few minutes.","OmniSyn 1.0.9",MessageBoxButtons.YesNo)!=DialogResult.Yes) return 2;
            var start=new ProcessStartInfo(exe,"--test-example"){
                WorkingDirectory=folder,UseShellExecute=false,CreateNoWindow=true
            };
            foreach(string key in start.EnvironmentVariables.Keys.Cast<string>().ToArray())
                if(new[]{"PYTHON","CONDA","QT_","PYSIDE","OMP_","NUMBA_","MPL","DIAMOND"}.Any(p=>key.ToUpperInvariant().StartsWith(p)))
                    start.EnvironmentVariables.Remove(key);
            start.EnvironmentVariables["PATH"]=Environment.SystemDirectory;
            start.EnvironmentVariables["PYTHONNOUSERSITE"]="1";
            using(Process child=Process.Start(start)) {
                if(!child.WaitForExit(360000)) throw new TimeoutException("Timeout / 超时");
                code=child.ExitCode;
            }
            status=(code==0?"PASS":"FAIL")+"  1.0.9 / exit="+code+"\r\nSHA256 "+digest+
                "\r\nTemporary extraction; System32 path; built-in example, 1 block / 40 anchors, export and navigation."+
                "\r\nThis does not check if Windows is clean or verify the desktop shortcut.";
        } catch(Exception e) {status="FAIL: "+e.Message;code=1;}
        try {
            File.WriteAllText(note,DateTime.UtcNow.ToString("o")+"\r\n64-bit OS="+Environment.Is64BitOperatingSystem+"\r\n"+status,Encoding.UTF8);
        } catch(Exception) {note="Cannot write test receipt.";code=1;}
        if(!quiet)MessageBox.Show((zh?(code==0?"模拟示例通过。":"验收失败。"):"")+status+"\r\n"+note,"OmniSyn 1.0.9");
        return code;
    }
}
