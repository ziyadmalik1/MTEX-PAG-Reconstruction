function truth = make_synthetic_ctf(ctfFile,varargin)
% MAKE_SYNTHETIC_CTF  Write an artificial partially transformed EBSD map with
% a KNOWN prior austenite grain structure, for testing the reconstruction.
%
%   truth = make_synthetic_ctf('synthetic.ctf')
%   truth = make_synthetic_ctf(file,'OR','KS','retained',0.2,'seed',3)
%
% MTEX must be running. No experimental data are used. The map is built as:
%   1. Voronoi austenite grains with random orientations
%   2. Sigma3 twin lamellae in a fraction of the grains
%   3. a smooth lattice rotation inside every grain (mimics deformation)
%   4. fine lath-like blocks, each either retained FCC or one random BCC variant
%   5. pixel orientation noise and randomly missing (not indexed) pixels
%
% Options (name, value)
%   OR          'GT' (default), 'KS' or 'NW': OR used to create the BCC
%   size        [rows cols], default [300 400]
%   step        step size in um, default 0.34
%   numGrains   number of Voronoi grains, default 60
%   twinFrac    fraction of grains that contain a twin lamella, default 0.4
%   retained    area fraction of retained austenite, default 0.4
%   indexed     fraction of indexed pixels, default 0.83
%   noise       pixel orientation noise in degrees, default 0.5
%   gradient    peak lattice rotation within a grain in degrees, default 3
%   blockSize   mean transformation block size in pixels, default 25
%   randomChild true = BCC unrelated to the austenite (negative control)
%   seed        random seed, default 1
%
% Output: struct with the true label maps grainMap (twins separate) and
% parentMap (twins belong to their parent), both [rows cols], and settings.

ip = inputParser;
ip.addParameter('OR','GT');        ip.addParameter('size',[300 400]);
ip.addParameter('step',0.34);      ip.addParameter('numGrains',60);
ip.addParameter('twinFrac',0.4);   ip.addParameter('retained',0.4);
ip.addParameter('indexed',0.83);   ip.addParameter('noise',0.5);
ip.addParameter('gradient',3);     ip.addParameter('blockSize',25);
ip.addParameter('seed',1);         ip.addParameter('randomChild',false);
ip.parse(varargin{:}); o = ip.Results;

oldRng = rng(o.seed,'twister'); restoreRng = onCleanup(@() rng(oldRng));
nr = o.size(1); nc = o.size(2); n = nr*nc;
[X,Y] = meshgrid(1:nc,1:nr); P = [X(:) Y(:)];

csP = crystalSymmetry('m-3m',[3.66 3.66 3.66],'mineral','Iron fcc');
csC = crystalSymmetry('m-3m',[2.866 2.866 2.866],'mineral','Iron bcc');
switch upper(o.OR)
  case 'GT', p2c = orientation.GreningerTrojano(csP,csC);
  case 'KS', p2c = orientation.KurdjumovSachs(csP,csC);
  case 'NW', p2c = orientation.NishiyamaWassermann(csP,csC);
  otherwise, error('Unknown OR "%s".',o.OR);
end

% 1. austenite grains
seeds = [rand(o.numGrains,1)*nc rand(o.numGrains,1)*nr];
parentMap = nearestNeighbor(delaunayTriangulation(seeds),P);
oriP = orientation(rotation.rand(o.numGrains),csP);

% 2. twin lamellae: a straight band through the grain centre
oriIndex = parentMap; oriG = oriP(:); nG = o.numGrains;
twinRot = orientation.byAxisAngle(Miller(1,1,1,csP),60*degree,csP,csP);
for k = find(rand(1,o.numGrains) < o.twinFrac)
    in = find(parentMap==k); if isempty(in), continue; end
    c = mean(P(in,:),1); a = rand*pi;
    d = (P(in,1)-c(1))*cos(a) + (P(in,2)-c(2))*sin(a);
    w = (0.15+0.15*rand)*(max(d)-min(d));
    nG = nG+1; oriIndex(in(abs(d)<w/2)) = nG;
    oriG(nG) = oriP(k) * twinRot;
end
grainMap = connectedPieces(oriIndex,nr,nc);   % one label per connected 2D grain

% 3. orientation of every pixel: its grain plus a smooth lattice rotation
bend = o.gradient*degree*(sin(4*pi*X(:)/nc+parentMap)+cos(4*pi*Y(:)/nr+2*parentMap))/2;
rot = rotation.byAxisAngle(vector3d.Z,bend) .* rotation(oriG(oriIndex));
rot = rot(:);

% 4. blocks: elongated Voronoi cells, retained FCC or one BCC variant
nB = round(n/o.blockSize); b = [rand(nB,1)*nc rand(nB,1)*nr];
blockMap = nearestNeighbor(delaunayTriangulation(b(:,1)*0.4+b(:,2)*0.4, b(:,2)-b(:,1)), ...
                     [P(:,1)*0.4+P(:,2)*0.4, (P(:,2)-P(:,1))]);
isRA = rand(nB,1) < o.retained; isRA = isRA(blockMap);
p2cV = rotation(variants(p2c)); p2cV = p2cV(:);
variant = randi(length(p2cV),nB,1); variant = variant(blockMap);
rot(~isRA) = rot(~isRA) .* inv(p2cV(variant(~isRA)));
if o.randomChild
    blockRot = rotation.rand(nB); rot(~isRA) = blockRot(blockMap(~isRA));
end

% 5. noise, missing pixels, file
rot = rot .* rotation.byAxisAngle(vector3d.rand(n),abs(o.noise*degree*randn(n,1)));
phase = 2 - isRA; phase(rand(n,1) > o.indexed) = 0;
[p1,P2,p3] = Euler(rot,'Bunge');
E = mod([p1(:) P2(:) p3(:)]/degree,360); E(phase==0,:) = 0;

fid = fopen(ctfFile,'w'); assert(fid>0,'Cannot write %s',ctfFile);
fprintf(fid,['Channel Text File\r\nPrj\tSynthetic test map\r\nAuthor\t\r\nJobMode\tGrid\r\n' ...
  'XCells\t%d\r\nYCells\t%d\r\nXStep\t%.4f\r\nYStep\t%.4f\r\nAcqE1\t0\r\nAcqE2\t0\r\nAcqE3\t0\r\n'], ...
  nc,nr,o.step,o.step);
fprintf(fid,['Euler angles refer to Sample Coordinate system (CS0)!\tMag\t1000\tCoverage\t100\t' ...
  'Device\t0\tKV\t20\tTiltAngle\t70\tTiltAxis\t0\r\nPhases\t2\r\n']);
fprintf(fid,'3.660;3.660;3.660\t90.000;90.000;90.000\tIron fcc\t11\t225\t\t\tSynthetic\r\n');
fprintf(fid,'2.866;2.866;2.866\t90.000;90.000;90.000\tIron bcc\t11\t229\t\t\tSynthetic\r\n');
fprintf(fid,'Phase\tX\tY\tBands\tError\tEuler1\tEuler2\tEuler3\tMAD\tBC\tBS\r\n');
[~,idx] = sortrows([Y(:) X(:)]);       % row by row, as AZtec writes it
T = [phase (X(:)-1)*o.step (Y(:)-1)*o.step 8*(phase>0) 3*(phase==0) E 0.5*(phase>0) 100*ones(n,2)];
fprintf(fid,'%d\t%.4f\t%.4f\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%d\r\n',T(idx,:).');
fclose(fid);

truth = struct('grainMap',reshape(grainMap,nr,nc),'parentMap',reshape(parentMap,nr,nc),'settings',o);
end

function L = connectedPieces(M,nr,nc)
% label 4-connected regions of equal value
id = reshape(1:nr*nc,nr,nc); M = reshape(M,nr,nc);
h = M(:,1:end-1)==M(:,2:end); v = M(1:end-1,:)==M(2:end,:);
a = [id([h false(nr,1)]); id([v; false(1,nc)])];
b = [id([false(nr,1) h]); id([false(1,nc); v])];
L = conncomp(graph(a,b,[],nr*nc)).';
end
