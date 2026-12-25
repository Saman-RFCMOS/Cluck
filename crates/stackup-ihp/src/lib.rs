use quick_xml::events::Event;
use quick_xml::Reader;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use thiserror::Error;

/// Vacuum permittivity [F/m]
pub const EPS0: f64 = 8.854_187_812_8e-12;
/// Vacuum permeability [H/m]
pub const MU0: f64 = 4.0 * PI * 1e-7;
/// Reference temperature used by IHP SG13G2 sheet-resistance models [deg C]
pub const REF_TEMP_C: f64 = 26.85;
/// Fixed EPI (3.75 um) + BEOL oxide & passivation (16.13 um) height for SG13G2 [um]
pub const SG13G2_MIN_THICKNESS_UM: f64 = 19.88;

#[derive(Debug, Error)]
pub enum StackupError {
    #[error("chip total thickness ({0} um) must exceed SG13G2 EPI+BEOL height (19.88 um)")]
    InvalidChipThickness(f64),
    #[error("XML parse error: {0}")]
    Xml(String),
    #[error("missing required attribute '{0}' on <{1}>")]
    MissingAttr(&'static str, &'static str),
    #[error("invalid numeric attribute '{0}' = '{1}'")]
    InvalidNumber(&'static str, String),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum LayerRole {
    /// Planar routing conductor (Metal1..Metal5, TopMetal1, TopMetal2, MIM)
    Conductor { sigma0_s_per_m: f64, tc1_per_k: f64 },
    /// Vertical via interconnect (Via1..Via4, TopVia1, TopVia2, Vmim)
    Via { sigma0_s_per_m: f64, tc1_per_k: f64 },
    /// Ideal PEC ground sheet (SUBGND = 250, BACKSIDEGND = 251)
    PecSheet,
    /// EM excitation port layer (GDS 201..249)
    Port(u8),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StackupLayer {
    pub name: String,
    pub gds_layer: i16,
    pub gds_datatype: i16,
    /// Bottom elevation relative to top of EPI (z = 0) [um]
    pub z_min_um: f64,
    /// Top elevation relative to top of EPI (z = 0) [um]
    pub z_max_um: f64,
    pub role: LayerRole,
}

impl StackupLayer {
    pub fn thickness_um(&self) -> f64 {
        (self.z_max_um - self.z_min_um).max(0.0)
    }

    /// Temperature-dependent conductivity: sigma(T) = sigma0 / (1 + tc1 * (T - 26.85))
    pub fn conductivity_at_temp(&self, temp_c: f64) -> Option<f64> {
        match self.role {
            LayerRole::Conductor { sigma0_s_per_m, tc1_per_k }
            | LayerRole::Via { sigma0_s_per_m, tc1_per_k } => {
                let denom = 1.0 + tc1_per_k * (temp_c - REF_TEMP_C);
                Some(sigma0_s_per_m / denom.max(0.1))
            }
            _ => None,
        }
    }

    /// Sheet resistance [Ohm/sq] at operating temperature
    pub fn sheet_resistance_ohm_per_sq(&self, temp_c: f64) -> Option<f64> {
        let t_m = self.thickness_um() * 1e-6;
        if t_m <= 0.0 {
            return None;
        }
        self.conductivity_at_temp(temp_c).map(|s| 1.0 / (s * t_m))
    }

    /// Classical electromagnetic skin depth delta = sqrt(2 / (w * mu0 * sigma)) [um]
    pub fn skin_depth_um(&self, freq_hz: f64, temp_c: f64) -> Option<f64> {
        if freq_hz <= 0.0 {
            return None;
        }
        let sigma = self.conductivity_at_temp(temp_c)?;
        let omega = 2.0 * PI * freq_hz;
        Some((2.0 / (omega * MU0 * sigma)).sqrt() * 1e6)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DielectricSlab {
    pub name: String,
    /// Bottom elevation relative to top of EPI (z = 0) [um]
    pub z_min_um: f64,
    /// Top elevation relative to top of EPI (z = 0) [um]
    pub z_max_um: f64,
    pub eps_r: f64,
    pub sigma_s_per_m: f64,
}

impl DielectricSlab {
    pub fn thickness_um(&self) -> f64 {
        (self.z_max_um - self.z_min_um).max(0.0)
    }

    /// Complex relative permittivity: eps_r - j * sigma / (omega * eps0)
    /// Returns (real, imag) where imag <= 0.
    pub fn complex_eps_r(&self, freq_hz: f64) -> (f64, f64) {
        if freq_hz <= 0.0 || self.sigma_s_per_m == 0.0 {
            return (self.eps_r, 0.0);
        }
        let omega = 2.0 * PI * freq_hz;
        (self.eps_r, -self.sigma_s_per_m / (omega * EPS0))
    }

    /// Dielectric loss tangent tan(delta) = sigma / (omega * eps0 * eps_r)
    pub fn loss_tangent(&self, freq_hz: f64) -> f64 {
        let (re, im) = self.complex_eps_r(freq_hz);
        (-im) / re
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Stackup {
    pub name: String,
    pub total_thickness_um: f64,
    pub air_thickness_um: f64,
    pub conformal_tm2_passivation: bool,
    pub dielectrics: Vec<DielectricSlab>,
    pub layers: Vec<StackupLayer>,
}

impl Stackup {
    /// Construct the verified IHP SG13G2 stackup for a given chip thickness
    /// (standard IHP defaults: 300.0 um or 200.0 um).
    /// Coordinate origin z = 0.0 um is placed at the top of the silicon EPI layer.
    pub fn ihp_sg13g2(total_thickness_um: f64) -> Result<Self, StackupError> {
        if total_thickness_um <= SG13G2_MIN_THICKNESS_UM {
            return Err(StackupError::InvalidChipThickness(total_thickness_um));
        }

        let bulk_thickness_um = total_thickness_um - SG13G2_MIN_THICKNESS_UM;
        let epi_thickness_um = 3.75;
        let z_wafer_bottom = -(bulk_thickness_um + epi_thickness_um);

        // Dielectrics ordered bottom-to-top
        let dielectrics = vec![
            DielectricSlab {
                name: "Substrate".into(),
                z_min_um: z_wafer_bottom,
                z_max_um: -epi_thickness_um,
                eps_r: 11.9,
                sigma_s_per_m: 2.0,
            },
            DielectricSlab {
                name: "EPI".into(),
                z_min_um: -epi_thickness_um,
                z_max_um: 0.0,
                eps_r: 11.9,
                sigma_s_per_m: 5.0,
            },
            DielectricSlab {
                name: "SiO2_BEOL".into(),
                z_min_um: 0.0,
                z_max_um: 14.23,
                eps_r: 4.1,
                sigma_s_per_m: 0.0,
            },
            DielectricSlab {
                name: "Passivation_Oxide".into(),
                z_min_um: 14.23,
                z_max_um: 15.73,
                eps_r: 4.1,
                sigma_s_per_m: 0.0,
            },
            DielectricSlab {
                name: "Passivation_Nitride".into(),
                z_min_um: 15.73,
                z_max_um: 16.13,
                eps_r: 7.0,
                sigma_s_per_m: 0.0,
            },
        ];

        // Conductors, vias, and PEC reference layers (IHP SG13G2 GDS layer map)
        // Al thin-film TC1 ~ 3.5e-3 / K (IHP published sheet-resistance tempco)
        let al_tc1 = 3.5e-3;
        let w_via_tc1 = 3.2e-3;

        let layers = vec![
            StackupLayer {
                name: "BACKSIDEGND".into(),
                gds_layer: 251,
                gds_datatype: 0,
                z_min_um: z_wafer_bottom,
                z_max_um: z_wafer_bottom,
                role: LayerRole::PecSheet,
            },
            StackupLayer {
                name: "SUBGND".into(),
                gds_layer: 250,
                gds_datatype: 0,
                z_min_um: 0.0,
                z_max_um: 0.0,
                role: LayerRole::PecSheet,
            },
            StackupLayer {
                name: "Metal1".into(),
                gds_layer: 8,
                gds_datatype: 0,
                z_min_um: 1.04,
                z_max_um: 1.46,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 2.164502e7, // 110 mOhm/sq @ 0.42 um
                    tc1_per_k: al_tc1,
                },
            },
            StackupLayer {
                name: "Via1".into(),
                gds_layer: 19,
                gds_datatype: 0,
                z_min_um: 1.46,
                z_max_um: 2.00,
                role: LayerRole::Via {
                    sigma0_s_per_m: 1.66e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "Metal2".into(),
                gds_layer: 10,
                gds_datatype: 0,
                z_min_um: 2.00,
                z_max_um: 2.49,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 2.319109e7, // 88 mOhm/sq @ 0.49 um
                    tc1_per_k: al_tc1,
                },
            },
            StackupLayer {
                name: "Via2".into(),
                gds_layer: 29,
                gds_datatype: 0,
                z_min_um: 2.49,
                z_max_um: 3.03,
                role: LayerRole::Via {
                    sigma0_s_per_m: 1.66e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "Metal3".into(),
                gds_layer: 30,
                gds_datatype: 0,
                z_min_um: 3.03,
                z_max_um: 3.52,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 2.319109e7,
                    tc1_per_k: al_tc1,
                },
            },
            StackupLayer {
                name: "Via3".into(),
                gds_layer: 49,
                gds_datatype: 0,
                z_min_um: 3.52,
                z_max_um: 4.06,
                role: LayerRole::Via {
                    sigma0_s_per_m: 1.66e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "Metal4".into(),
                gds_layer: 50,
                gds_datatype: 0,
                z_min_um: 4.06,
                z_max_um: 4.55,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 2.319109e7,
                    tc1_per_k: al_tc1,
                },
            },
            StackupLayer {
                name: "Via4".into(),
                gds_layer: 66,
                gds_datatype: 0,
                z_min_um: 4.55,
                z_max_um: 5.09,
                role: LayerRole::Via {
                    sigma0_s_per_m: 1.66e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "Metal5".into(),
                gds_layer: 67,
                gds_datatype: 0,
                z_min_um: 5.09,
                z_max_um: 5.58,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 2.319109e7,
                    tc1_per_k: al_tc1,
                },
            },
            StackupLayer {
                name: "MIM".into(),
                gds_layer: 36,
                gds_datatype: 0,
                z_min_um: 5.60,
                z_max_um: 5.75,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 1.0e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "TopVia1".into(),
                gds_layer: 125,
                gds_datatype: 0,
                z_min_um: 5.58,
                z_max_um: 6.43,
                role: LayerRole::Via {
                    sigma0_s_per_m: 2.19e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "Vmim".into(),
                gds_layer: 129,
                gds_datatype: 0,
                z_min_um: 5.75,
                z_max_um: 6.43,
                role: LayerRole::Via {
                    sigma0_s_per_m: 2.19e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "TopMetal1".into(),
                gds_layer: 126,
                gds_datatype: 0,
                z_min_um: 6.43,
                z_max_um: 8.43,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 2.777778e7, // 18 mOhm/sq @ 2.0 um
                    tc1_per_k: al_tc1,
                },
            },
            StackupLayer {
                name: "TopVia2".into(),
                gds_layer: 133,
                gds_datatype: 0,
                z_min_um: 8.43,
                z_max_um: 11.23,
                role: LayerRole::Via {
                    sigma0_s_per_m: 3.14e6,
                    tc1_per_k: w_via_tc1,
                },
            },
            StackupLayer {
                name: "TopMetal2".into(),
                gds_layer: 134,
                gds_datatype: 0,
                z_min_um: 11.23,
                z_max_um: 14.23,
                role: LayerRole::Conductor {
                    sigma0_s_per_m: 3.030303e7, // 11 mOhm/sq @ 3.0 um
                    tc1_per_k: al_tc1,
                },
            },
        ];

        Ok(Self {
            name: format!("IHP_SG13G2_{:.0}um", total_thickness_um),
            total_thickness_um,
            air_thickness_um: total_thickness_um,
            conformal_tm2_passivation: true,
            dielectrics,
            layers,
        })
    }

    pub fn layer_by_name(&self, name: &str) -> Option<&StackupLayer> {
        self.layers.iter().find(|l| l.name == name)
    }

    pub fn layer_by_gds(&self, gds_layer: i16, gds_datatype: i16) -> Option<&StackupLayer> {
        self.layers
            .iter()
            .find(|l| l.gds_layer == gds_layer && l.gds_datatype == gds_datatype)
    }

    /// True if GDS datatype is SG13G2 dummy fill (22) or keepout/nofill (23)
    pub fn is_ignored_fill_datatype(gds_datatype: i16) -> bool {
        gds_datatype == 22 || gds_datatype == 23
    }

    /// Returns port index (1..=49) if GDS layer belongs to gds2palace port convention (201..=249)
    pub fn port_number_from_gds(gds_layer: i16) -> Option<u8> {
        if (201..=249).contains(&gds_layer) {
            Some((gds_layer - 200) as u8)
        } else {
            None
        }
    }

    /// Total dielectric stack height (sum of all slabs) [um]
    pub fn computed_chip_height_um(&self) -> f64 {
        self.dielectrics.iter().map(|d| d.thickness_um()).sum()
    }

    /// Parse a Cluck/IHP XML stackup file (e.g. packages/web/public/data/SG13G2_300um.xml)
    pub fn from_xml(xml: &str) -> Result<Self, StackupError> {
        let mut reader = Reader::from_str(xml);
        reader.config_mut().trim_text(true);

        let mut name = String::from("UnnamedStackup");
        let mut total_thickness_um = 300.0;
        let mut air_thickness_um = 300.0;
        let mut conformal_tm2_passivation = true;
        let mut dielectrics = Vec::new();
        let mut layers = Vec::new();
        let mut buf = Vec::new();

        loop {
            match reader.read_event_into(&mut buf) {
                Ok(Event::Start(ref e)) | Ok(Event::Empty(ref e)) => {
                    let tag = e.name();
                    match tag.as_ref() {
                        b"Stackup" => {
                            for attr in e.attributes().flatten() {
                                let k = attr.key.as_ref();
                                let v = attr
                                    .unescape_value()
                                    .map_err(|err| StackupError::Xml(err.to_string()))?;
                                match k {
                                    b"name" => name = v.into_owned(),
                                    b"total_thickness_um" => {
                                        total_thickness_um = parse_f64("total_thickness_um", &v)?
                                    }
                                    b"air_thickness_um" => {
                                        air_thickness_um = parse_f64("air_thickness_um", &v)?
                                    }
                                    b"conformal_tm2" => {
                                        conformal_tm2_passivation = v.as_ref() == "true"
                                    }
                                    _ => {}
                                }
                            }
                        }
                        b"Dielectric" => {
                            let mut d_name = None;
                            let mut z_min = None;
                            let mut z_max = None;
                            let mut eps_r = None;
                            let mut sigma = 0.0;
                            for attr in e.attributes().flatten() {
                                let v = attr
                                    .unescape_value()
                                    .map_err(|err| StackupError::Xml(err.to_string()))?;
                                match attr.key.as_ref() {
                                    b"name" => d_name = Some(v.into_owned()),
                                    b"z_min_um" => z_min = Some(parse_f64("z_min_um", &v)?),
                                    b"z_max_um" => z_max = Some(parse_f64("z_max_um", &v)?),
                                    b"eps_r" => eps_r = Some(parse_f64("eps_r", &v)?),
                                    b"sigma" => sigma = parse_f64("sigma", &v)?,
                                    _ => {}
                                }
                            }
                            dielectrics.push(DielectricSlab {
                                name: d_name
                                    .ok_or(StackupError::MissingAttr("name", "Dielectric"))?,
                                z_min_um: z_min
                                    .ok_or(StackupError::MissingAttr("z_min_um", "Dielectric"))?,
                                z_max_um: z_max
                                    .ok_or(StackupError::MissingAttr("z_max_um", "Dielectric"))?,
                                eps_r: eps_r
                                    .ok_or(StackupError::MissingAttr("eps_r", "Dielectric"))?,
                                sigma_s_per_m: sigma,
                            });
                        }
                        b"Layer" => {
                            let mut l_name = None;
                            let mut gds_layer = None;
                            let mut gds_dt = 0i16;
                            let mut z_min = None;
                            let mut z_max = None;
                            let mut role_str = String::new();
                            let mut sigma0 = 0.0;
                            let mut tc1 = 0.0;

                            for attr in e.attributes().flatten() {
                                let v = attr
                                    .unescape_value()
                                    .map_err(|err| StackupError::Xml(err.to_string()))?;
                                match attr.key.as_ref() {
                                    b"name" => l_name = Some(v.into_owned()),
                                    b"gds_layer" => gds_layer = Some(parse_i16("gds_layer", &v)?),
                                    b"gds_datatype" => gds_dt = parse_i16("gds_datatype", &v)?,
                                    b"z_min_um" => z_min = Some(parse_f64("z_min_um", &v)?),
                                    b"z_max_um" => z_max = Some(parse_f64("z_max_um", &v)?),
                                    b"role" => role_str = v.into_owned(),
                                    b"sigma0" => sigma0 = parse_f64("sigma0", &v)?,
                                    b"tc1" => tc1 = parse_f64("tc1", &v)?,
                                    _ => {}
                                }
                            }

                            let role = match role_str.as_str() {
                                "conductor" => LayerRole::Conductor {
                                    sigma0_s_per_m: sigma0,
                                    tc1_per_k: tc1,
                                },
                                "via" => LayerRole::Via {
                                    sigma0_s_per_m: sigma0,
                                    tc1_per_k: tc1,
                                },
                                "pec_sheet" => LayerRole::PecSheet,
                                other => {
                                    return Err(StackupError::Xml(format!(
                                        "unknown layer role '{}'",
                                        other
                                    )))
                                }
                            };

                            layers.push(StackupLayer {
                                name: l_name.ok_or(StackupError::MissingAttr("name", "Layer"))?,
                                gds_layer: gds_layer
                                    .ok_or(StackupError::MissingAttr("gds_layer", "Layer"))?,
                                gds_datatype: gds_dt,
                                z_min_um: z_min
                                    .ok_or(StackupError::MissingAttr("z_min_um", "Layer"))?,
                                z_max_um: z_max
                                    .ok_or(StackupError::MissingAttr("z_max_um", "Layer"))?,
                                role,
                            });
                        }
                        _ => {}
                    }
                }
                Ok(Event::Eof) => break,
                Err(err) => return Err(StackupError::Xml(err.to_string())),
                _ => {}
            }
            buf.clear();
        }

        if total_thickness_um <= SG13G2_MIN_THICKNESS_UM {
            return Err(StackupError::InvalidChipThickness(total_thickness_um));
        }

        Ok(Self {
            name,
            total_thickness_um,
            air_thickness_um,
            conformal_tm2_passivation,
            dielectrics,
            layers,
        })
    }
}

fn parse_f64(attr: &'static str, s: &str) -> Result<f64, StackupError> {
    s.parse::<f64>()
        .map_err(|_| StackupError::InvalidNumber(attr, s.to_string()))
}

fn parse_i16(attr: &'static str, s: &str) -> Result<i16, StackupError> {
    s.parse::<i16>()
        .map_err(|_| StackupError::InvalidNumber(attr, s.to_string()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sg13g2_300um_and_200um_heights() {
        let s300 = Stackup::ihp_sg13g2(300.0).unwrap();
        assert!((s300.computed_chip_height_um() - 300.0).abs() < 1e-9);
        assert!((s300.dielectrics[0].thickness_um() - 280.12).abs() < 1e-9);

        let s200 = Stackup::ihp_sg13g2(200.0).unwrap();
        assert!((s200.computed_chip_height_um() - 200.0).abs() < 1e-9);
        assert!((s200.dielectrics[0].thickness_um() - 180.12).abs() < 1e-9);

        assert!(Stackup::ihp_sg13g2(19.88).is_err());
    }

    #[test]
    fn test_sheet_resistances_match_ihp_spec() {
        let s = Stackup::ihp_sg13g2(300.0).unwrap();

        let check = |name: &str, expected_mohm: f64| {
            let rs_mohm = s
                .layer_by_name(name)
                .unwrap()
                .sheet_resistance_ohm_per_sq(REF_TEMP_C)
                .unwrap()
                * 1e3;
            assert!(
                (rs_mohm - expected_mohm).abs() < 0.05,
                "{}: got {:.3} mOhm/sq, expected {:.3}",
                name,
                rs_mohm,
                expected_mohm
            );
        };

        check("Metal1", 110.0);
        check("Metal2", 88.0);
        check("Metal5", 88.0);
        check("TopMetal1", 18.0);
        check("TopMetal2", 11.0);
    }

    #[test]
    fn test_skin_depth_and_substrate_loss_tangent() {
        let s = Stackup::ihp_sg13g2(300.0).unwrap();
        let tm2 = s.layer_by_name("TopMetal2").unwrap();

        // At 10 GHz, delta(TM2) ~ 0.914 um (< 3.0 um metal thickness -> skin effect required)
        let delta_10g = tm2.skin_depth_um(10e9, REF_TEMP_C).unwrap();
        assert!((delta_10g - 0.9143).abs() < 0.005, "got {}", delta_10g);

        // Bulk Si (sigma = 2.0 S/m, eps_r = 11.9) at 10 GHz -> tan(delta) ~ 0.3021
        let sub = &s.dielectrics[0];
        let tand = sub.loss_tangent(10e9);
        assert!((tand - 0.3021).abs() < 0.001, "got {}", tand);
    }

    #[test]
    fn test_xml_file_matches_builtin_sg13g2_300um() {
        let xml = include_str!("../../../packages/web/public/data/SG13G2_300um.xml");
        let parsed = Stackup::from_xml(xml).expect("XML should parse cleanly");
        let builtin = Stackup::ihp_sg13g2(300.0).unwrap();

        assert!((parsed.computed_chip_height_um() - 300.0).abs() < 1e-6);
        assert_eq!(parsed.layers.len(), builtin.layers.len());
        assert_eq!(parsed.dielectrics.len(), builtin.dielectrics.len());

        let tm2 = parsed.layer_by_gds(134, 0).expect("TopMetal2 134/0");
        assert_eq!(tm2.name, "TopMetal2");
        assert_eq!(Stackup::port_number_from_gds(201), Some(1));
        assert!(Stackup::is_ignored_fill_datatype(22));
    }
}
