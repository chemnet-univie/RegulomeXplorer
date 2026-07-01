CREATE TABLE `Compound` (
	`id` INTEGER NOT NULL AUTO_INCREMENT UNIQUE,
	`code` VARCHAR(25) NOT NULL,
	`name` VARCHAR(512) UNIQUE,
	`abbreviation` VARCHAR(100),
	`image_id` INTEGER,
	`metal_id` INTEGER,
	`sum formula` VARCHAR(255),
	`mw [g/mol]` FLOAT,
	`solubility [mM]` FLOAT,
	`solvent type` VARCHAR(50),
	`solvent concentration [mg/mL]` FLOAT,
	`ic50 value [µM]` FLOAT,
	`ic50 value uncertainty [µM]` FLOAT,
	`ic50 cell line` VARCHAR(255),
	`ic50 duration [h]` FLOAT,
	`literature` TEXT(65535),
	`comment` TEXT(65535),
	PRIMARY KEY(`id`)
);


CREATE TABLE `Measurement` (
	`id` INTEGER NOT NULL AUTO_INCREMENT UNIQUE,
	`date` DATETIME NOT NULL,
	`compound_id` INTEGER,
	`treatmentScheme_id` INTEGER NOT NULL,
	`cyt_lfq_intensity` JSON,
	`cyt_additional_data` JSON,
	`ne_lfq_intensity` JSON,
	`ne_additional_data` JSON,
	`proliferation_data` JSON,
	PRIMARY KEY(`id`)
);


CREATE TABLE `TreatmentScheme` (
	`id` INTEGER NOT NULL AUTO_INCREMENT UNIQUE,
	`date` DATETIME NOT NULL,
	`operator` VARCHAR(255) NOT NULL,
	`machine` VARCHAR(255) NOT NULL,
	`cell` VARCHAR(255) NOT NULL,
	`protein list` JSON NOT NULL,
	PRIMARY KEY(`id`)
) COMMENT='Measurement of Control, DrugA, DrugB';


CREATE TABLE `MeasurementComparisson` (
	`id` INTEGER NOT NULL AUTO_INCREMENT UNIQUE,
	`treatmentScheme_id` INTEGER NOT NULL,
	`control_id` INTEGER NOT NULL,
	`drug_id` INTEGER NOT NULL,
	`data` JSON NOT NULL,
	PRIMARY KEY(`id`)
);


CREATE TABLE `Metal` (
	`id` INTEGER NOT NULL AUTO_INCREMENT UNIQUE,
	`name` VARCHAR(50) NOT NULL UNIQUE,
	`abreviation` VARCHAR(20) NOT NULL UNIQUE,
	PRIMARY KEY(`id`)
);


CREATE TABLE `Image` (
	`id` INTEGER NOT NULL AUTO_INCREMENT UNIQUE,
	`name` VARCHAR(255),
	`type` VARCHAR(25),
	`data` MEDIUMBLOB,
	PRIMARY KEY(`id`)
);


ALTER TABLE `Measurement`
ADD FOREIGN KEY(`compound_id`) REFERENCES `Compound`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;
ALTER TABLE `Measurement`
ADD FOREIGN KEY(`treatmentScheme_id`) REFERENCES `TreatmentScheme`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;
ALTER TABLE `MeasurementComparisson`
ADD FOREIGN KEY(`control_id`) REFERENCES `Measurement`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;
ALTER TABLE `MeasurementComparisson`
ADD FOREIGN KEY(`treatmentScheme_id`) REFERENCES `TreatmentScheme`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;
ALTER TABLE `Compound`
ADD FOREIGN KEY(`metal_id`) REFERENCES `Metal`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;
ALTER TABLE `MeasurementComparisson`
ADD FOREIGN KEY(`drug_id`) REFERENCES `Measurement`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;
ALTER TABLE `Compound`
ADD FOREIGN KEY(`image_id`) REFERENCES `Image`(`id`)
ON UPDATE NO ACTION ON DELETE NO ACTION;