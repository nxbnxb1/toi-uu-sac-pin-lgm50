function F = griddedInterpolant(x, v, method, extrap) %#ok<INUSD>
%GRIDDEDINTERPOLANT  Thay the toi thieu cho Octave (khong co ham nay), CHI dung trong
% dfn_Ktable.m: noi suy 1 chieu pchip, tra ve function handle F(q).
% Ngoai khoang luoi: noi suy pchip ngoai suy (luoi K la [-0.1, 1.1], stoich DFN
% luon nam trong [1e-4, 1 - 1e-4] vi su kien dung, nen nhanh nay khong dung toi).
if ~strcmp(method, 'pchip'), error('griddedInterpolant shim: chi ho tro pchip'); end
pp = interp1(x(:), v(:), 'pchip', 'pp');
F = @(q) reshape(ppval(pp, q(:)), size(q));
end
