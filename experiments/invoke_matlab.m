function invoke_matlab(root, command, task)
% Run one isolated single-thread process with normal preferences and a saved log.
folder=fullfile(root,'.local','logs'); if ~isfolder(folder), mkdir(folder); end
logfile=fullfile(folder,task+"_"+string(datetime('now',Format='yyyyMMdd_HHmmss_SSS'))+".log");
info=System.Diagnostics.ProcessStartInfo; info.FileName=fullfile(matlabroot,'bin','matlab.exe');
info.Arguments=sprintf('-wait -singleCompThread -sd "%s" -logfile "%s" -batch "%s"',root,logfile,command);
info.CreateNoWindow=true; info.UseShellExecute=false;
process=System.Diagnostics.Process; process.StartInfo=info; cleanup=onCleanup(@() process.Dispose());
fprintf('Starting %s. Log: %s\n',task,logfile); assert(process.Start());
while ~process.HasExited, pause(2); process.Refresh(); end
assert(process.ExitCode==0,'%s failed. Inspect %s.',task,logfile);
fprintf('%s completed. Log: %s\n',task,logfile);
end
