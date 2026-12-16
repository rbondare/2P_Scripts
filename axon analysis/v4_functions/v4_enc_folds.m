function F = v4_enc_folds(use, dt, P)
% V4_ENC_FOLDS  folds of the regression model (encoding.py Folds): time is cut into chunks of P.enc_chunk_s (60 s); the usable chunks are dealt round-robin to P.enc_n_outer
%   outer folds, so every fold holds a share of every stimulus block (contiguous folds would put all trials of one stimulus type into one fold).  A held-out chunk is
%   purged from the training set +- P.enc_gap_s (longer than the lag / kernel edge).  The penalty is chosen by the same scheme one level down (P.enc_n_inner folds).
%   F.outer{f}: train, test (logical rows), inner (struct array itr / ite), test_chunks;  F.chunk (0-based chunk of every row), F.alive (usable chunks)
use = use(:);  nb = numel(use);
A = round(P.enc_chunk_s / dt);  gap = round(P.enc_gap_s / dt);
chunk = floor((0:nb - 1).' / A);
alive = unique(chunk(use));
if numel(alive) < 6; error('v4_enc_folds:short', 'too short: %d usable chunks of %g s', numel(alive), P.enc_chunk_s); end
nOut = min(P.enc_n_outer, floor(numel(alive) / 2));
F = struct('nb', nb, 'A', A, 'gap', gap, 'chunk', chunk, 'alive', alive, 'n_outer', nOut, 'outer', {cell(1, nOut)});
rk = (0:numel(alive) - 1).';
for f = 1:nOut
    te_ch = alive(mod(rk, nOut) == f - 1);  tr_ch = alive(mod(rk, nOut) ~= f - 1);
    tr = use & ismember(chunk, tr_ch) & ~purge_rows(te_ch, A, gap, nb);
    te = use & ismember(chunk, te_ch);
    k = min(P.enc_n_inner, max(floor(numel(tr_ch) / 2), 2));
    rk2 = (0:numel(tr_ch) - 1).';
    inner = struct('itr', {}, 'ite', {});
    for g = 1:k
        ite_ch = tr_ch(mod(rk2, k) == g - 1);  itr_ch = tr_ch(mod(rk2, k) ~= g - 1);
        ite = tr & ismember(chunk, ite_ch);
        itr = tr & ismember(chunk, itr_ch) & ~purge_rows(ite_ch, A, gap, nb);
        if any(ite) && any(itr); inner(end + 1) = struct('itr', itr, 'ite', ite); end %#ok<AGROW>
    end
    F.outer{f} = struct('train', tr, 'test', te, 'inner', inner, 'test_chunks', te_ch);
end
end

function bad = purge_rows(ch, A, gap, nb)
bad = false(nb, 1);
for c = ch(:).'; bad(max(c * A - gap, 0) + 1:min((c + 1) * A + gap, nb)) = true; end
end
