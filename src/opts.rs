//! bwamem.h 的 mem_opt_t 及其默认值。

pub const F_PE: i32 = 0x2;
pub const F_NOPAIRING: i32 = 0x4;
pub const F_ALL: i32 = 0x8;
pub const F_NO_MULTI: i32 = 0x10;
pub const F_NO_RESCUE: i32 = 0x20;
pub const F_REF_HDR: i32 = 0x100;
pub const F_SOFTCLIP: i32 = 0x200;
pub const F_SMARTPE: i32 = 0x400;
pub const F_PRIMARY5: i32 = 0x800;
pub const F_KEEP_SUPP_MAPQ: i32 = 0x1000;
pub const F_XB: i32 = 0x2000;

/// 5x5 打分矩阵。编码 5（输入里的 '-'）在 C 里会读到下一行的开头或矩阵后面的填充 0，
/// 所以这里多留几个 0，用同样的下标 `target * 5 + query` 访问。
pub type ScoreMatrix = [i8; 32];

#[derive(Clone, Copy)]
pub struct MemOpt {
    pub a: i32,
    pub b: i32,
    pub o_del: i32,
    pub e_del: i32,
    pub o_ins: i32,
    pub e_ins: i32,
    pub pen_unpaired: i32,
    pub pen_clip5: i32,
    pub pen_clip3: i32,
    pub w: i32,
    pub zdrop: i32,
    pub max_mem_intv: u64,
    /// C 里的 T：输出的最低分
    pub min_out_score: i32,
    pub flag: i32,
    pub min_seed_len: i32,
    pub min_chain_weight: i32,
    pub max_chain_extend: i32,
    pub split_factor: f32,
    pub split_width: i32,
    pub max_occ: i32,
    pub max_chain_gap: i32,
    pub n_threads: i32,
    pub chunk_size: i32,
    pub mask_level: f32,
    pub drop_ratio: f32,
    pub xa_drop_ratio: f32,
    pub mask_level_redun: f32,
    pub mapq_coef_len: f32,
    /// 在 C 里就是 int，log(50) 截断成 3
    pub mapq_coef_fac: i32,
    pub max_ins: i32,
    pub max_matesw: i32,
    pub max_xa_hits: i32,
    pub max_xa_hits_alt: i32,
    pub mat: ScoreMatrix,
}

impl MemOpt {
    pub fn new() -> MemOpt {
        MemOpt {
            a: 1,
            b: 4,
            o_del: 6,
            e_del: 1,
            o_ins: 6,
            e_ins: 1,
            pen_unpaired: 17,
            pen_clip5: 5,
            pen_clip3: 5,
            w: 100,
            zdrop: 100,
            max_mem_intv: 20,
            min_out_score: 30,
            flag: 0,
            min_seed_len: 19,
            min_chain_weight: 0,
            max_chain_extend: 1 << 30,
            split_factor: 1.5,
            split_width: 10,
            max_occ: 500,
            max_chain_gap: 10000,
            n_threads: 1,
            chunk_size: 10000000,
            mask_level: 0.50,
            drop_ratio: 0.50,
            xa_drop_ratio: 0.80,
            mask_level_redun: 0.95,
            mapq_coef_len: 50.0,
            mapq_coef_fac: 3,
            max_ins: 10000,
            max_matesw: 50,
            max_xa_hits: 5,
            max_xa_hits_alt: 200,
            mat: score_matrix(1, 4),
        }
    }

    pub fn has(&self, flag: i32) -> bool {
        self.flag & flag != 0
    }
}

/// bwa_fill_scmat
pub fn score_matrix(a: i32, b: i32) -> ScoreMatrix {
    let mut mat = [0i8; 32];
    for i in 0..5 {
        for j in 0..5 {
            mat[i * 5 + j] = if i == 4 || j == 4 { -1 } else if i == j { a as i8 } else { b.wrapping_neg() as i8 };
        }
    }
    mat
}
