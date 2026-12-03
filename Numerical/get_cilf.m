function get_cilf(numDir, apiUrl)
% GET_CILF  Make the C-iLF code available to the numerical case study.
%
%   get_cilf(numDir)
%   get_cilf(numDir, apiUrl)
%
%   The standard and complex-valued iLF (iLF.m) and the stabilisation
%   diagram with pole selection (stabilisation_diagram.m) belong to the
%   tutorial software [2] and are not part of this repository. Called by
%   main.m after the path set-up, this function makes them available in
%   the first of three ways that applies:
%
%   1. Both files are already on the MATLAB path as one copy of [2]:
%      stabilisation_diagram.m lies in the folder of iLF.m or in its
%      Utilities subfolder. That copy is used.
%   2. The folder numDir/C-iLF already holds both files, from an earlier
%      run or copied there by hand. The folder is added to the path.
%   3. Otherwise the latest release of [2] is downloaded from Zenodo
%      through its concept DOI, 10.5281/zenodo.24756623. iLF.m,
%      Utilities/stabilisation_diagram.m and the licence of [2] are copied
%      into numDir/C-iLF, together with SOURCE.txt, which records the
%      version used, and the folder is added to the path. Later runs use
%      this folder (way 2); delete it to fetch the latest release again.
%
%   The results of [1] were verified with version 10.5281/zenodo.24757281
%   of [2]. A one-line message in the Command Window says which copy is
%   used.
%
%   INPUT
%   -----
%   numDir : char, full path of the Numerical folder
%   apiUrl : char, optional, Zenodo API address of the record of [2];
%            default 'https://zenodo.org/api/records/24756623'
%
%   ERRORS
%   ------
%   get_cilf:unavailable  the files are not on the path or in numDir/C-iLF
%                         and could not be downloaded; the message says how
%                         to supply them by hand
%
%   DEPENDENCIES: none; the download needs an internet connection
%
%   LICENCE: Creative Commons Attribution 4.0 International (CC BY 4.0) (see LICENSE at the repository root)
%
%   AUTHOR(S): G. Dessena
%              Department of Aerospace Engineering, Universidad Carlos III de Madrid
%              gdessena@ing.uc3m.es
%
%   REFERENCES:
%     [1] G. Dessena, M. Civera, and A. Marcos, "Complex-valued data
%         partitioning for experimental modal analysis with the Loewner
%         Framework," arXiv:2612.02349, 2026. Preprint.
%     [2] G. Dessena, "A tutorial for the complex-valued partitioning
%         version of the improved Loewner Framework for modal analysis,"
%         Software, Universidad Carlos III de Madrid, 2026,
%         doi: 10.5281/zenodo.24756623.
% =========================================================================

if nargin < 2 || isempty(apiUrl)
    apiUrl = 'https://zenodo.org/api/records/24756623';
end
cilfDir = fullfile(numDir, 'C-iLF');

% 1. Copy of C-iLF on the MATLAB path
iLFPath = which('iLF');
if is_installed_pair(iLFPath, which('stabilisation_diagram'), cilfDir)
    fprintf('C-iLF: using the copy on the MATLAB path, %s\n', fileparts(iLFPath));
    return
end

% 2. Copy in numDir/C-iLF
if isfile(fullfile(cilfDir, 'iLF.m')) && isfile(fullfile(cilfDir, 'stabilisation_diagram.m'))
    addpath(cilfDir);
    fprintf('C-iLF: using %s (%s)\n', cilfDir, recorded_doi(cilfDir));
    return
end

% 3. Download from Zenodo
try
    doi = fetch_cilf(apiUrl, cilfDir);
catch err
    error('get_cilf:unavailable', ['C-iLF could not be fetched from Zenodo (%s). ' ...
        'Download the C-iLF record, DOI 10.5281/zenodo.24756623 (the results were ' ...
        'verified with version 10.5281/zenodo.24757281), then either add its folder ' ...
        'and its Utilities subfolder to the MATLAB path, or copy iLF.m and ' ...
        'Utilities/stabilisation_diagram.m into %s, and run main.m again.'], ...
        err.message, cilfDir);
end
addpath(cilfDir);
fprintf('C-iLF: iLF.m and stabilisation_diagram.m fetched from %s into %s\n', doi, cilfDir);
end

% -------------------------------------------------------------------------
function ok = is_installed_pair(iLFPath, sdPath, cilfDir)
% True when both files were found as .m files outside cilfDir and
% stabilisation_diagram.m lies in the folder of iLF.m or in its Utilities
% subfolder.
ok = false;
if ~(is_m_file(iLFPath) && is_m_file(sdPath))
    return
end
iLFDir = fileparts(iLFPath);
if same_folder(iLFDir, cilfDir)
    return
end
sdDir = fileparts(sdPath);
ok = same_folder(sdDir, iLFDir) || same_folder(sdDir, fullfile(iLFDir, 'Utilities'));
end

function tf = is_m_file(p)
tf = ~isempty(p) && endsWith(p, '.m', 'IgnoreCase', true) && isfile(p);
end

function tf = same_folder(a, b)
tf = strcmpi(clean_dir(a), clean_dir(b));
end

function d = clean_dir(d)
d = strrep(strrep(d, '/', filesep), '\', filesep);
while numel(d) > 1 && d(end) == filesep
    d(end) = [];
end
end

% -------------------------------------------------------------------------
function doi = recorded_doi(cilfDir)
% Version DOI from the doi line of SOURCE.txt, if the file exists.
doi = 'source not recorded';
src = fullfile(cilfDir, 'SOURCE.txt');
if ~isfile(src)
    return
end
lines = splitlines(fileread(src));
for k = 1:numel(lines)
    if startsWith(lines{k}, 'doi:')
        doi = strtrim(extractAfter(lines{k}, 'doi:'));
        return
    end
end
end

% -------------------------------------------------------------------------
function doi = fetch_cilf(apiUrl, cilfDir)
% Download the release archive of C-iLF, copy the two files and the
% licence into cilfDir and write SOURCE.txt. The temporary zip and folder
% are removed on exit, whether the download succeeds or not.
resp = webread(apiUrl, weboptions('Timeout', 60, 'ContentType', 'json'));
entry = zip_entry(resp.files);

tmpZip = [tempname '.zip'];
tmpDir = tempname;
cleanup = onCleanup(@() remove_temp(tmpZip, tmpDir));

websave(tmpZip, entry.links.self, weboptions('Timeout', 300));
unzip(tmpZip, tmpDir);

top = dir(tmpDir);
top = top([top.isdir] & ~ismember({top.name}, {'.', '..'}));
if numel(top) ~= 1
    error('the archive does not have a single top folder');
end
root = fullfile(tmpDir, top.name);

rel = {'iLF.m', fullfile('Utilities', 'stabilisation_diagram.m'), 'LICENSE'};
src = fullfile(root, rel);
missing = rel(~cellfun(@isfile, src));
if ~isempty(missing)
    error('the archive does not contain %s', strjoin(missing, ', '));
end

if ~isfolder(cilfDir)
    mkdir(cilfDir);
end
for k = 1:numel(src)
    copyfile(src{k}, cilfDir);
end

doi = char(string(resp.doi));
checksum = 'not given';
if isfield(entry, 'checksum')
    checksum = char(string(entry.checksum));
end
fid = fopen(fullfile(cilfDir, 'SOURCE.txt'), 'w');
if fid < 0
    error('SOURCE.txt could not be written in %s', cilfDir);
end
fprintf(fid, 'record: %s\n', char(string(resp.id)));
fprintf(fid, 'doi: %s\n', doi);
fprintf(fid, 'file: %s\n', entry.links.self);
fprintf(fid, 'checksum: %s\n', checksum);
fprintf(fid, 'fetched: %s\n', char(datetime('today', 'Format', 'yyyy-MM-dd')));
fclose(fid);
clear cleanup
end

function entry = zip_entry(files)
% First entry of the record file list whose key ends in .zip. The list
% comes back from webread as a struct array, or as a cell array when the
% entries differ in their fields.
if isstruct(files)
    files = num2cell(files);
end
for k = 1:numel(files)
    f = files{k};
    if isstruct(f) && isfield(f, 'key') && endsWith(f.key, '.zip', 'IgnoreCase', true)
        entry = f;
        return
    end
end
error('the Zenodo record lists no .zip file');
end

function remove_temp(tmpZip, tmpDir)
if isfile(tmpZip)
    delete(tmpZip);
end
if isfolder(tmpDir)
    rmdir(tmpDir, 's');
end
end
