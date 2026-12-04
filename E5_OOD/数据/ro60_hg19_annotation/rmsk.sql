-- MySQL dump 10.13  Distrib 5.6.26, for Linux (x86_64)
--
-- Host: localhost    Database: hg19
-- ------------------------------------------------------
-- Server version	5.6.26

/*!40101 SET @OLD_CHARACTER_SET_CLIENT=@@CHARACTER_SET_CLIENT */;
/*!40101 SET @OLD_CHARACTER_SET_RESULTS=@@CHARACTER_SET_RESULTS */;
/*!40101 SET @OLD_COLLATION_CONNECTION=@@COLLATION_CONNECTION */;
/*!40101 SET NAMES utf8 */;
/*!40103 SET @OLD_TIME_ZONE=@@TIME_ZONE */;
/*!40103 SET TIME_ZONE='+00:00' */;
/*!40101 SET @OLD_SQL_MODE=@@SQL_MODE, SQL_MODE='' */;
/*!40111 SET @OLD_SQL_NOTES=@@SQL_NOTES, SQL_NOTES=0 */;

--
-- Table structure for table `rmsk`
--

DROP TABLE IF EXISTS `rmsk`;
/*!40101 SET @saved_cs_client     = @@character_set_client */;
/*!40101 SET character_set_client = utf8 */;
CREATE TABLE `rmsk` (
  `bin` smallint(5) unsigned NOT NULL DEFAULT '0',
  `swScore` int(10) unsigned NOT NULL DEFAULT '0',
  `milliDiv` int(10) unsigned NOT NULL DEFAULT '0',
  `milliDel` int(10) unsigned NOT NULL DEFAULT '0',
  `milliIns` int(10) unsigned NOT NULL DEFAULT '0',
  `genoName` varchar(255) NOT NULL DEFAULT '',
  `genoStart` int(10) unsigned NOT NULL DEFAULT '0',
  `genoEnd` int(10) unsigned NOT NULL DEFAULT '0',
  `genoLeft` int(11) NOT NULL DEFAULT '0',
  `strand` char(1) NOT NULL DEFAULT '',
  `repName` varchar(255) NOT NULL DEFAULT '',
  `repClass` varchar(255) NOT NULL DEFAULT '',
  `repFamily` varchar(255) NOT NULL DEFAULT '',
  `repStart` int(11) NOT NULL DEFAULT '0',
  `repEnd` int(11) NOT NULL DEFAULT '0',
  `repLeft` int(11) NOT NULL DEFAULT '0',
  `id` char(1) NOT NULL DEFAULT '',
  KEY `genoName` (`genoName`(14),`bin`)
) ENGINE=MyISAM DEFAULT CHARSET=latin1;
/*!40101 SET character_set_client = @saved_cs_client */;

/*!40103 SET TIME_ZONE=@OLD_TIME_ZONE */;

/*!40101 SET SQL_MODE=@OLD_SQL_MODE */;
/*!40101 SET CHARACTER_SET_CLIENT=@OLD_CHARACTER_SET_CLIENT */;
/*!40101 SET CHARACTER_SET_RESULTS=@OLD_CHARACTER_SET_RESULTS */;
/*!40101 SET COLLATION_CONNECTION=@OLD_COLLATION_CONNECTION */;
/*!40111 SET SQL_NOTES=@OLD_SQL_NOTES */;

-- Dump completed on 2020-03-22  3:27:54
