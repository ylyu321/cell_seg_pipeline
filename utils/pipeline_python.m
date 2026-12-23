function pipeline_python(cfg,out,script)
args={cfg.python,fullfile(cfg.root,'python',script),fullfile(out,'config.json')};
% Quote paths for the local POSIX shell.
quote=char(39);
args=cellfun(@(s) [quote strrep(char(s),quote,[quote '"' quote '"' quote]) quote],args,'UniformOutput',false);
status=system(strjoin(args,' '));
assert(status==0,'Python stage failed: %s',script);
end
