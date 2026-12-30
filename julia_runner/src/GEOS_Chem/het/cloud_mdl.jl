const MDL_TAUC = 3600.0          # s — cloud lifetime (Cloud_CH2O_MDL :3798)
const MDL_F_AG = 0.664           # f_MDL_ag, the non-processed yield share (:3803)

"""
    _k_mdl(sc, c) -> k [s⁻¹]

Cloud_CH2O_MDL transcription: Y_MDL = 0 when LWC ≤ 0 (the :3826 guard),
else SafeDiv((1−FC)·0.664 + 1/(1.38e-5·e^(6242/T)·T·LWC),
1 + (1+0.0391·e^(−208/T))/(5.39e-7·e^(6034/T)·T·LWC)); ratio =
SafeDiv([MDL], [CH2O]+[MDL], 0); Y′ = max(0, Y − (1−Y)·ratio) (the S24
clamp — MDL already formed suppresses further net conversion); K = Y′·FC/3600
(S25: FC enters BOTH the yield and the final fold, so K is not plain ∝ FC).
"""
function _k_mdl(sc::HetScenario, c)
    lwc = sc.LWC
    y = 0.0
    if lwc > 0.0
        ynum = (1.0 - sc.CldFr) * MDL_F_AG +
               1.0 / (1.38e-5 * exp(6242.0 / sc.T) * sc.T * lwc)
        yden = 1.0 + (1.0 + 0.0391 * exp(-208.0 / sc.T)) /
                      (5.39e-7 * exp(6034.0 / sc.T) * sc.T * lwc)
        y = _safe_div(ynum, yden, 0.0)
    end
    ratio = _safe_div(get(c, "MDL", 0.0),
                      get(c, "CH2O", 0.0) + get(c, "MDL", 0.0), 0.0)
    return max(0.0, y - (1.0 - y) * ratio) * (sc.CldFr / MDL_TAUC)
end
