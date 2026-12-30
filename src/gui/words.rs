//! What parameters and numbers are, in English and Korean, with what other programs call them.

use crate::engine::Experiment;
use crate::project::groups::{Group, group};
use serde::{Deserialize, Serialize};

use crate::gui::summary::ABOUT_CHI2;

/// Of the explanations; the names on the screen are English.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum Language {
    #[default]
    English,
    Korean,
}

impl Language {
    pub const ALL: [Self; 2] = [Self::English, Self::Korean];

    pub const fn word(self) -> &'static str {
        match self {
            Self::English => "English",
            Self::Korean => "한국어",
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct About {
    pub english: &'static str,
    pub korean: &'static str,
    /// Other names, in small letters, by which it is found.
    pub aliases: &'static [&'static str],
}

impl About {
    pub const fn text(&self, language: Language) -> &'static str {
        match language {
            Language::English => self.english,
            Language::Korean => self.korean,
        }
    }

    /// One letter alone is the start of too much.
    pub fn is_called(&self, text: &str) -> bool {
        let text = text.trim().to_lowercase();
        let named = |alias: &&str| *alias == text || (text.len() > 1 && alias.starts_with(&text));
        self.aliases.iter().any(named)
    }
}

const fn about(
    english: &'static str,
    korean: &'static str,
    aliases: &'static [&'static str],
) -> About {
    About {
        english,
        korean,
        aliases,
    }
}

pub static RWP: About = about(
    "Weighted misfit of the whole curve, with the background in it; it cannot come below Rexp.",
    "곡선 전체의 가중 불일치도입니다. 배경이 포함되며 Rexp보다 작아질 수 없습니다.",
    &["rwp", "wrp", "weighted profile r"],
);
pub static RP: About = about(
    "Misfit of the whole curve without weights.",
    "가중치 없이 구한 곡선 전체의 불일치도입니다.",
    &["rp", "profile r"],
);
pub static BRAGG_R: About = about(
    "Misfit of the intensities of the reflections of a phase, without weights. The data are shared \
     among overlapping lines as the model has them, which favours the model.",
    "상의 반사 세기만 비교한 불일치도로, 가중치가 없습니다. 겹친 선은 모델의 비율대로 데이터를 나누므로 \
     모델에 유리하게 나옵니다.",
    &["bragg r", "r_bragg", "rb"],
);
pub static REXP: About = about(
    "What Rwp would be if only the counting noise were left.",
    "계수 잡음만 남았을 때의 Rwp입니다. 이보다 더 잘 맞을 수는 없습니다.",
    &["rexp", "expected r"],
);
pub static CHI2: About = about(
    ABOUT_CHI2,
    "Chi2는 (Rwp / Rexp)²이고, GSAS-II의 GOF는 그 제곱근입니다. 계수가 많으면 Rexp가 매우 \
     작아져서 모델의 작은 결함도 Chi2를 크게 만듭니다. Chi2가 크다는 것만으로 모델이 틀렸다고 \
     할 수 없으니 차이 곡선과 Result의 Worst regions를 보십시오.",
    &["chi2", "chi", "gof", "goodness of fit"],
);
pub static REFINE: About = about(
    "Refine it. FullProf: a codeword that is not 0. GSAS-II: the refine flag.",
    "이 값을 정련합니다. FullProf에서는 0이 아닌 codeword, GSAS-II에서는 refine 표시에 해당합니다.",
    &["refine", "codeword", "flag", "vary", "free"],
);
pub static LIMITS: About = about(
    "0 to 1, from 0 or to 1 limits the refined value.\n\
     A uiso or occ stops at 0 unless it has a limit below it, as in from -0.02.\n\
     = 2 * {LaB6/a} + 1 ties it to other parameters; FullProf does so with one codeword for \
     several parameters, GSAS-II with a constraint. = 1 - {LaB6/B/occ} from 0 to 1 also keeps \
     what comes out within limits.\n\
     Nothing takes the limits or the formula away.",
    "0 to 1, from 0, to 1처럼 쓰면 정련 값의 범위를 제한합니다.\n\
     uiso와 occ는 from -0.02처럼 더 낮은 한계를 주지 않으면 0에서 멈춥니다.\n\
     = 2 * {LaB6/a} + 1처럼 쓰면 다른 파라미터에 묶입니다. FullProf에서 여러 파라미터에 같은 \
     codeword를 주는 것, GSAS-II의 constraint에 해당합니다. \
     = 1 - {LaB6/B/occ} from 0 to 1처럼 쓰면 식의 결과도 그 범위 안에 머뭅니다.\n\
     비워 두면 한계나 식이 없어집니다.",
    &["limits", "tie", "constraint", "codeword", "equivalence"],
);

static WAVELENGTH: About = about(
    "Wavelength. It moves the peaks as the cell does: refine it only with a known cell.",
    "파장입니다. 격자 상수처럼 피크를 옮기므로 격자를 아는 시료에서만 정련하십시오.",
    &["wavelength", "lambda", "lam", "energy"],
);
static LINE_WAVELENGTH: About = about(
    "Wavelength of this emission line alone. It stays where the wavelength of the first line moves \
     the others: refine it for a line whose peaks stand off those of the first.",
    "이 방출선만의 파장입니다. 첫 번째 선의 파장을 옮겨도 이 값은 그대로입니다. 이 선의 피크가 \
     첫 번째 선의 피크와 어긋날 때 정련하십시오.",
    &["wavelength", "lambda", "lam2", "k alpha 2", "ka2", "line"],
);
static LINE_RATIO: About = about(
    "Intensity of this emission line over that of the first. It starts from the ratio of the \
     weights: refine it where the peaks of both lines are seen apart.",
    "첫 번째 방출선에 대한 이 방출선의 세기 비입니다. 가중치의 비에서 시작합니다. 두 선의 피크가 \
     따로 보일 때 정련하십시오.",
    &[
        "ratio",
        "lambda ratio",
        "i2/i1",
        "ka2",
        "k alpha 2",
        "weight",
        "line",
    ],
);
static HALF_WAVELENGTH: About = about(
    "Share of λ/2 in the beam, which adds the intensity of the reflection 2h 2k 2l to that of h k l.",
    "빔에 섞인 λ/2의 비율로, 반사 h k l의 세기에 2h 2k 2l의 세기를 더합니다.",
    &["half wavelength", "lambda/2", "harmonic"],
);
static SCALE: About = about(
    "Scale of the phase: how strong its peaks are.",
    "상의 스케일입니다. 그 상의 피크 전체의 세기를 정합니다.",
    &["scale", "phase fraction", "intensity"],
);
static BACKGROUND: About = about(
    "Part of the background under the peaks.",
    "피크 아래에 깔린 배경의 일부입니다.",
    &["background", "bkg", "bac", "chebyshev"],
);
static ZERO: About = about(
    "Error of the zero of 2θ, added to every peak position. FullProf: Zero, with the same sign.",
    "2θ 영점의 오차로, 모든 피크 위치에 더해집니다. FullProf의 Zero와 부호가 같습니다.",
    &["zero", "zero shift", "offset", "2theta"],
);
static DISPLACEMENT: About = about(
    "How far a flat sample that turns with the detector (Bragg-Brentano) is off the axis, which \
     moves peaks by cos θ. A plate under a fixed beam or in transmission has offsets instead. \
     FullProf: SyCos. GSAS-II: Sample displacement.",
    "검출기와 함께 도는 평판 시료(Bragg-Brentano)가 회전축에서 벗어난 거리입니다. 피크를 cos θ에 \
     비례해 옮깁니다. 고정된 빔을 받는 평판이나 투과 배치에서는 offset을 씁니다. FullProf의 \
     SyCos, GSAS-II의 Sample displacement에 해당합니다.",
    &["displacement", "sample shift", "shft", "sycos"],
);
static ACROSS: About = about(
    "How far the sample is off the axis at right angles to the beam. FullProf: SyCos. \
     GSAS-II: Sample X displ.",
    "시료가 빔에 수직인 방향으로 회전축에서 벗어난 거리입니다. FullProf의 SyCos, GSAS-II의 \
     Sample X displ.에 해당합니다.",
    &["displacement", "sample shift", "displacex", "sycos"],
);
static ALONG: About = about(
    "How far the sample is off the axis along the beam. FullProf: SySin. GSAS-II: Sample Y displ.",
    "시료가 빔 방향으로 회전축에서 벗어난 거리입니다. FullProf의 SySin, GSAS-II의 Sample Y \
     displ.에 해당합니다.",
    &["displacement", "sample shift", "displacey", "sysin"],
);
static CELL: About = about(
    "Cell: an edge in Å or an angle in degrees. The symmetry ties what has to be equal.",
    "격자 상수로, 모서리는 Å, 각은 도 단위입니다. 대칭 때문에 같아야 하는 값은 서로 묶여 있습니다.",
    &["cell", "lattice", "unit cell"],
);
static GAUSSIAN: About = about(
    "Gaussian width of the peaks: variance = U tan²θ + V tan θ + W. FullProf writes FWHM² \
     (8 ln 2 times as large), GSAS-II the variance in 0.0001 deg².",
    "피크의 Gaussian 폭으로, 분산 = U tan²θ + V tan θ + W입니다. FullProf는 FWHM²(8 ln 2배), \
     GSAS-II는 0.0001 deg² 단위의 분산으로 씁니다.",
    &[
        "gaussian",
        "caglioti",
        "uvw",
        "u v w",
        "resolution",
        "width",
    ],
);
static LORENTZ_COS: About = about(
    "Lorentzian width that goes with 1/cos θ, as from small crystallites. GSAS-II: X, in 0.01 \
     deg. FullProf calls it Y.",
    "1/cos θ에 비례하는 Lorentzian 폭으로, 결정립이 작을 때 생깁니다. GSAS-II에서는 X(0.01 deg \
     단위)이고, FullProf에서는 이것을 Y라고 부릅니다.",
    &["lorentzian", "size", "crystallite", "xy", "x y", "width"],
);
static LORENTZ_TAN: About = about(
    "Lorentzian width that goes with tan θ, as from microstrain. GSAS-II: Y, in 0.01 deg. \
     FullProf calls it X.",
    "tan θ에 비례하는 Lorentzian 폭으로, 미세 변형이 있을 때 생깁니다. GSAS-II에서는 Y(0.01 deg \
     단위)이고, FullProf에서는 이것을 X라고 부릅니다.",
    &["lorentzian", "strain", "microstrain", "xy", "x y", "width"],
);
static AXIAL: About = about(
    "Asymmetry at low angles from the heights of sample (S) and slit (H) over the distance L. \
     FullProf: S_L and D_L. GSAS-II: SH/L, one number for both.",
    "낮은 각에서 피크가 비대칭이 되는 정도로, 시료(S)와 슬릿(H)의 높이를 거리 L로 나눈 값입니다. \
     FullProf에서는 S_L과 D_L, GSAS-II에서는 둘을 합친 SH/L입니다.",
    &[
        "sh/l",
        "s/l",
        "h/l",
        "d_l",
        "d/l",
        "asymmetry",
        "axial divergence",
    ],
);
static POSITION: About = about(
    "Coordinate of the atom, as a fraction of the cell edge.",
    "원자의 좌표로, 격자 모서리에 대한 비율입니다.",
    &["position", "coordinate", "xyz", "atom"],
);
static OCCUPANCY: About = about(
    "Share of the site that is filled, from 0 to 1. GSAS-II: frac. FullProf: Occ, which has the \
     multiplicity of the site in it, so its number is another one.",
    "자리가 채워진 비율로, 0에서 1 사이입니다. GSAS-II의 frac입니다. FullProf의 Occ에는 자리의 \
     중복도가 들어 있어 숫자가 다릅니다.",
    &["occupancy", "occ", "frac", "site"],
);
static THERMAL: About = about(
    "Mean square displacement of the atom, in Å². FullProf: Biso = 8π² Uiso. GSAS-II: Uiso.",
    "원자의 평균 제곱 변위(열진동)로, Å² 단위입니다. FullProf는 Biso = 8π² Uiso, GSAS-II는 \
     Uiso를 씁니다.",
    &[
        "biso",
        "uiso",
        "b",
        "dw",
        "debye-waller",
        "thermal",
        "adp",
        "displacement",
    ],
);
static ANISOTROPIC: About = about(
    "Mean square displacement of the atom by direction, in Å². GSAS-II: U11 to U23. FullProf \
     writes β without a unit.",
    "방향에 따라 다른 원자의 평균 제곱 변위로, Å² 단위입니다. GSAS-II의 U11~U23이며, FullProf는 \
     단위가 없는 β로 씁니다.",
    &[
        "uaniso",
        "anisotropic",
        "beta",
        "thermal",
        "adp",
        "debye-waller",
    ],
);
static SHELL_RADIUS: About = about(
    "Radius in Å of the sphere about the site that the atom is spread over, as in a molecule that \
     turns.",
    "회전하는 분자처럼 원자가 자리 둘레에 퍼져 있는 구의 반지름으로, Å 단위입니다.",
    &["shell", "sphere", "radius", "c60"],
);
static BODY_SIZE: About = about(
    "Size in Å of the body about the site that the atom is spread through: the radius of a \
     ball, a semi-axis of an ellipsoid or of the section of a cylinder, or the full length of a \
     cylinder.",
    "원자가 자리 둘레에 퍼져 있는 물체의 크기로, Å 단위입니다. 공의 반지름, 타원체나 원기둥 단면의 \
     반축 길이, 또는 원기둥의 전체 길이입니다.",
    &["ball", "ellipsoid", "cylinder", "disk", "body"],
);
static SHELL: About = about(
    "Coefficient of a spherical harmonic in the density of the atom on its sphere; with all at 0 \
     the density is even. The mean square of each harmonic over the sphere is 1.",
    "구 위에 퍼진 원자 밀도의 구면 조화 함수 계수입니다. 모두 0이면 밀도가 고릅니다. 각 함수의 \
     제곱을 구 위에서 평균하면 1입니다.",
    &["shell", "sphere", "harmonics", "c60"],
);
static OVERALL: About = about(
    "B of the whole phase, in Å², on top of what its atoms have: every |F|² is multiplied by \
     exp(-2B sin²θ/λ²). It is negative where the atoms were given too much. With the uiso of every \
     atom free it cannot be told from them. FullProf: Bov.",
    "상 전체에 걸리는 B로, Å² 단위이며 원자마다의 값에 더해집니다. 모든 |F|²에 \
     exp(-2B sin²θ/λ²)를 곱합니다. 원자에 준 값이 너무 크면 음수가 됩니다. 모든 원자의 uiso를 \
     함께 정련하면 서로 구별되지 않습니다. FullProf의 Bov입니다.",
    &[
        "bov",
        "b overall",
        "overall",
        "biso",
        "thermal",
        "displacement",
        "debye-waller",
    ],
);

/// What a parameter is, where it is of a kind that other programs have too.
pub fn parameter(experiment: &Experiment, name: &str) -> Option<&'static About> {
    let last = name.rsplit('/').next().unwrap_or(name);
    let last = last.strip_prefix("magnetic_").unwrap_or(last);
    let letters = last.trim_end_matches(|c: char| c.is_ascii_digit());
    Some(match (group(experiment, name), letters) {
        (Group::Data, "half_wavelength") => &HALF_WAVELENGTH,
        (Group::Data, "ratio") => &LINE_RATIO,
        (Group::Data, _) if last == "wavelength" => &WAVELENGTH,
        (Group::Data, _) => &LINE_WAVELENGTH,
        (Group::Scale, "scale") => &SCALE,
        (Group::Scale, _) => &BACKGROUND,
        (Group::Zero, "zero") => &ZERO,
        (Group::Zero, "displacement") => &DISPLACEMENT,
        (Group::Zero, "offset_across") => &ACROSS,
        (Group::Zero, "offset_along") => &ALONG,
        (Group::Cell, _) => &CELL,
        (Group::Widths, "U" | "V" | "W") => &GAUSSIAN,
        (Group::Widths, "X") => &LORENTZ_COS,
        (Group::Widths, "Y") => &LORENTZ_TAN,
        (Group::Widths, "S_L" | "H_L") => &AXIAL,
        (Group::Atoms, "x" | "y" | "z") => &POSITION,
        (Group::Atoms, "occ") => &OCCUPANCY,
        (Group::Atoms, "uiso") => &THERMAL,
        (Group::Atoms, "b_overall") => &OVERALL,
        (Group::Atoms, "radius") => &SHELL_RADIUS,
        (Group::Atoms, "radius_1" | "radius_2" | "radius_3" | "length") => &BODY_SIZE,
        (Group::Atoms, _) if last.starts_with("shell_") => &SHELL,
        (Group::Atoms, _) => &ANISOTROPIC,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_letter_alone_finds_only_what_is_called_so() {
        assert!(THERMAL.is_called("Biso") && THERMAL.is_called("B") && THERMAL.is_called("ther"));
        assert!(!THERMAL.is_called("u") && !THERMAL.is_called("") && !THERMAL.is_called("iso"));
        assert!(CHI2.is_called("GOF"));
    }
}
