//! IBM System/360 8-byte excess-64 base-16 floating-point codec used by GDS-II.

const MANT_BITS: u32 = 56;
const MANT_MASK: u64 = (1u64 << MANT_BITS) - 1;
const TWO_POW_56: f64 = (1u64 << MANT_BITS) as f64;

/// Decode an 8-byte big-endian GDS-II real into an IEEE-754 `f64`.
pub fn decode_ibm_f64(bytes: [u8; 8]) -> f64 {
    let raw = u64::from_be_bytes(bytes);
    let mant = raw & MANT_MASK;
    if mant == 0 {
        return 0.0;
    }
    let sign = if (raw >> 63) != 0 { -1.0 } else { 1.0 };
    let exp_raw = ((raw >> MANT_BITS) & 0x7F) as i32;
    let exp16 = exp_raw - 64;
    let frac = (mant as f64) / TWO_POW_56;
    sign * frac * 16.0_f64.powi(exp16)
}

/// Encode an IEEE-754 `f64` into an 8-byte big-endian GDS-II real.
pub fn encode_ibm_f64(val: f64) -> [u8; 8] {
    if !val.is_finite() || val == 0.0 {
        return [0u8; 8];
    }
    let sign = if val < 0.0 { 1u64 << 63 } else { 0 };
    let mut mag = val.abs();
    let mut exp: i32 = 64;

    while mag >= 1.0 {
        mag /= 16.0;
        exp += 1;
    }
    while mag < (1.0 / 16.0) {
        mag *= 16.0;
        exp -= 1;
    }

    let mut mant = (mag * TWO_POW_56).round() as u64;
    if mant >= (1u64 << MANT_BITS) {
        mant >>= 4;
        exp += 1;
    }

    if exp < 0 {
        return [0u8; 8];
    }
    if exp > 127 {
        exp = 127;
        mant = MANT_MASK;
    }

    let raw = sign | ((exp as u64) << MANT_BITS) | mant;
    raw.to_be_bytes()
}
