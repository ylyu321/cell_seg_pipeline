function S = load_somite_tiff(outputFile)
% Load the original crop fields from data/metadata.mat and the ImageJ TIFF.
% Optional outputFile saves a new MAT file without overwriting existing data.
base = fullfile(fileparts(mfilename('fullpath')),'data');
M = load(fullfile(base,'metadata.mat'));
file = fullfile(base,M.tiffFile);
d = dir(file);
assert(isscalar(d) && d.bytes == M.tiffBytes,'Missing or incomplete TIFF. Run git lfs pull.');
if nargin > 0
    assert(~isfile(outputFile) && endsWith(outputFile,'.mat'),'Choose a new .mat output path.');
end
S = load(fullfile(base,'metadata.mat'),'ids','centroidsXYZ0','centersXYZ','originXYZ0','spacingXYZum','t');
sz = M.sizeXYZ([2 1 3]);
S.membrane = zeros(sz,M.pixelType);
S.nuclei = zeros(sz,M.pixelType);
reader = Tiff(file,'r');
cleanup = onCleanup(@()close(reader));
for z = 1:sz(3)
    S.membrane(:,:,z) = read(reader);
    nextDirectory(reader);
    S.nuclei(:,:,z) = read(reader);
    if z < sz(3), nextDirectory(reader); end
end
assert(lastDirectory(reader),'Unexpected extra TIFF pages.');
if nargin > 0, save(outputFile,'-struct','S','-v7.3'); end
end
