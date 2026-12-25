//! Minimal binary GDS-II writer for verification fixtures and clean-GDS exports.

use crate::ibm_float::encode_ibm_f64;

pub struct GdsWriter {
    buf: Vec<u8>,
}

impl GdsWriter {
    /// Start a GDS-II library (default units: 1 nm DBU, 1 um user unit).
    pub fn new(lib_name: &str, user_unit_per_dbu: f64, meters_per_dbu: f64) -> Self {
        let mut w = Self { buf: Vec::new() };
        w.write_i16(0x00, 600); // HEADER v6.0
        w.write_bgn(0x01); // BGNLIB
        w.write_ascii(0x02, lib_name); // LIBNAME
        w.write_units(user_unit_per_dbu, meters_per_dbu);
        w
    }

    pub fn begin_cell(&mut self, name: &str) {
        self.write_bgn(0x05); // BGNSTR
        self.write_ascii(0x06, name); // STRNAME
    }

    pub fn end_cell(&mut self) {
        self.write_empty(0x07); // ENDSTR
    }

    pub fn add_boundary(&mut self, layer: i16, datatype: i16, xy: &[(i32, i32)]) {
        self.write_empty(0x08); // BOUNDARY
        self.write_i16(0x0D, layer);
        self.write_i16(0x0E, datatype);
        let mut closed = xy.to_vec();
        if let (Some(&first), Some(&last)) = (closed.first(), closed.last()) {
            if first != last {
                closed.push(first);
            }
        }
        self.write_xy(&closed);
        self.write_empty(0x11); // ENDEL
    }

    pub fn add_rect(&mut self, layer: i16, datatype: i16, x0: i32, y0: i32, x1: i32, y1: i32) {
        self.add_boundary(layer, datatype, &[(x0, y0), (x1, y0), (x1, y1), (x0, y1)]);
    }

    pub fn add_path(
        &mut self,
        layer: i16,
        datatype: i16,
        pathtype: i16,
        width: i32,
        xy: &[(i32, i32)],
    ) {
        self.write_empty(0x09); // PATH
        self.write_i16(0x0D, layer);
        self.write_i16(0x0E, datatype);
        self.write_i16(0x21, pathtype);
        self.write_i32(0x0F, width);
        self.write_xy(xy);
        self.write_empty(0x11); // ENDEL
    }

    pub fn add_sref(
        &mut self,
        sname: &str,
        reflect_x: bool,
        mag: f64,
        angle_deg: f64,
        x: i32,
        y: i32,
    ) {
        self.write_empty(0x0A); // SREF
        self.write_ascii(0x12, sname);
        self.write_strans(reflect_x, mag, angle_deg);
        self.write_xy(&[(x, y)]);
        self.write_empty(0x11); // ENDEL
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_aref(
        &mut self,
        sname: &str,
        reflect_x: bool,
        mag: f64,
        angle_deg: f64,
        cols: i16,
        rows: i16,
        xy: [(i32, i32); 3],
    ) {
        self.write_empty(0x0B); // AREF
        self.write_ascii(0x12, sname);
        self.write_strans(reflect_x, mag, angle_deg);
        self.buf.extend_from_slice(&8u16.to_be_bytes());
        self.buf.push(0x13); // COLROW
        self.buf.push(0x02);
        self.buf.extend_from_slice(&cols.to_be_bytes());
        self.buf.extend_from_slice(&rows.to_be_bytes());
        self.write_xy(&xy);
        self.write_empty(0x11); // ENDEL
    }

    pub fn finish(mut self) -> Vec<u8> {
        self.write_empty(0x04); // ENDLIB
        self.buf
    }

    fn write_empty(&mut self, rec_type: u8) {
        self.buf.extend_from_slice(&4u16.to_be_bytes());
        self.buf.push(rec_type);
        self.buf.push(0x00);
    }

    fn write_bgn(&mut self, rec_type: u8) {
        self.buf.extend_from_slice(&28u16.to_be_bytes());
        self.buf.push(rec_type);
        self.buf.push(0x02);
        self.buf.extend_from_slice(&[0u8; 24]);
    }

    fn write_i16(&mut self, rec_type: u8, val: i16) {
        self.buf.extend_from_slice(&6u16.to_be_bytes());
        self.buf.push(rec_type);
        self.buf.push(0x02);
        self.buf.extend_from_slice(&val.to_be_bytes());
    }

    fn write_i32(&mut self, rec_type: u8, val: i32) {
        self.buf.extend_from_slice(&8u16.to_be_bytes());
        self.buf.push(rec_type);
        self.buf.push(0x03);
        self.buf.extend_from_slice(&val.to_be_bytes());
    }

    fn write_ascii(&mut self, rec_type: u8, s: &str) {
        let mut bytes = s.as_bytes().to_vec();
        if bytes.len() % 2 == 1 {
            bytes.push(0);
        }
        let len = (4 + bytes.len()) as u16;
        self.buf.extend_from_slice(&len.to_be_bytes());
        self.buf.push(rec_type);
        self.buf.push(0x06);
        self.buf.extend_from_slice(&bytes);
    }

    fn write_units(&mut self, u_per_dbu: f64, m_per_dbu: f64) {
        self.buf.extend_from_slice(&20u16.to_be_bytes());
        self.buf.push(0x03);
        self.buf.push(0x05);
        self.buf.extend_from_slice(&encode_ibm_f64(u_per_dbu));
        self.buf.extend_from_slice(&encode_ibm_f64(m_per_dbu));
    }

    fn write_strans(&mut self, reflect_x: bool, mag: f64, angle_deg: f64) {
        let bits: u16 = if reflect_x { 0x8000 } else { 0 };
        self.buf.extend_from_slice(&6u16.to_be_bytes());
        self.buf.push(0x1A); // STRANS
        self.buf.push(0x01);
        self.buf.extend_from_slice(&bits.to_be_bytes());

        self.buf.extend_from_slice(&12u16.to_be_bytes());
        self.buf.push(0x1B); // MAG
        self.buf.push(0x05);
        self.buf.extend_from_slice(&encode_ibm_f64(mag));

        self.buf.extend_from_slice(&12u16.to_be_bytes());
        self.buf.push(0x1C); // ANGLE
        self.buf.push(0x05);
        self.buf.extend_from_slice(&encode_ibm_f64(angle_deg));
    }

    fn write_xy(&mut self, xy: &[(i32, i32)]) {
        let len = (4 + 8 * xy.len()) as u16;
        self.buf.extend_from_slice(&len.to_be_bytes());
        self.buf.push(0x10);
        self.buf.push(0x03);
        for &(x, y) in xy {
            self.buf.extend_from_slice(&x.to_be_bytes());
            self.buf.extend_from_slice(&y.to_be_bytes());
        }
    }
}
